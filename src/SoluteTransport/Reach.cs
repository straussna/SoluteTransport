namespace SoluteTransport;

/// <summary>
/// One-dimensional solute transport model of a stream reach (OTIS, Runkel
/// 1998) that solves the advection-dispersion equation with lateral inflow,
/// transient storage, streambed sorption and first-order decay by the
/// Crank-Nicolson finite-difference method.
/// </summary>
/// <remarks>
/// <para>
/// The reach is divided into segments of equal length <c>dx</c>; segment
/// <c>i</c> (0-based) is centred at <c>(i + 0.5) * dx</c>. Main-channel,
/// storage-zone and streambed-sediment equations are decoupled as in
/// Runkel (1998) equations (25)–(30), so each time step is one tridiagonal
/// solve (Thomas algorithm) followed by direct storage-zone and
/// streambed-sediment updates. The tridiagonal coefficients are constant in
/// time, so the elimination factors are computed once; the simulation holds
/// two time levels in memory and stores only the requested time levels.
/// </para>
/// <para>
/// The flow rate is steady and changes along the reach by
/// <c>QLin - QLout</c> per unit length (Runkel and Broshears 1991, equation
/// A20). The flow rate at each segment centre follows Runkel and Broshears
/// (1991), equation (31), starting from <c>Q</c> at the upstream boundary.
/// Lateral outflow removes water at the main-channel concentration, so it
/// changes the solute balance only through the flow rate.
/// </para>
/// <para>
/// Boundary conditions follow Runkel and Broshears (1991), appendix B: the
/// upstream boundary is a fixed concentration <c>Cbc</c> at the upstream face
/// of the first segment (equations B10–B14), and the downstream boundary is a
/// fixed dispersive flux <c>D ∂C/∂x</c> at the downstream face of the last
/// segment (equations B15–B18); a flux of zero is a zero-gradient condition.
/// </para>
/// </remarks>
public class Reach
{
    private readonly int segmentCount;
    private readonly int timeStepCount;
    private readonly double[] upstreamConcentration;

    // Right-hand side of equation (17) at segment i:
    //   explicitLower[i] C[i-1] + explicitDiagonal[i] C[i] + explicitUpper[i] C[i+1]
    //   + storageWeight CS[i] + sedimentWeight CSed[i] + sourceTerm,
    // plus upstreamWeight (Cbc[j] + Cbc[j+1]) in the first segment and
    // downstreamTerm in the last.
    private readonly double[] explicitLower;
    private readonly double[] explicitDiagonal;
    private readonly double[] explicitUpper;
    private readonly double storageWeight;
    private readonly double sedimentWeight;
    private readonly double sourceTerm;
    private readonly double upstreamWeight;
    private readonly double downstreamTerm;

    // Equations (25) and (26) as
    //   CS[j+1]   = storageOld CS[j]     + storageFromC (C[j] + C[j+1]) + storageTerm
    //   CSed[j+1] = sedimentOld CSed[j]  + sedimentFromC (C[j] + C[j+1]).
    private readonly double storageOld;
    private readonly double storageFromC;
    private readonly double storageTerm;
    private readonly double sedimentOld;
    private readonly double sedimentFromC;

    // Thomas-algorithm factors of the constant Crank-Nicolson matrix:
    // lower band, modified upper band and reciprocal pivots.
    private readonly double[] implicitLower;
    private readonly double[] modifiedUpper;
    private readonly double[] reciprocalPivot;

    /// <summary>
    /// Initialises a new reach transport model.
    /// </summary>
    /// <param name="reachLength">Length of the reach (m); rounded to a whole number of segments.</param>
    /// <param name="duration">Simulation duration (s); rounded to a whole number of time steps.</param>
    /// <param name="dt">Time step (s).</param>
    /// <param name="dx">Segment length (m).</param>
    /// <param name="upstreamConcentration">
    /// Upstream concentration <c>Cbc</c> (kg/m³), the solute concentration at
    /// the upstream boundary, at each time level <c>j</c> (time
    /// <c>j * dt</c>). Values beyond the array length are treated as zero.
    /// </param>
    /// <param name="parameters">Physical and chemical parameters of the reach.</param>
    /// <param name="downstreamDispersiveFlux">
    /// Downstream dispersive flux <c>D ∂C/∂x</c> (kg/m²/s) at the downstream
    /// boundary (DSBOUND); zero gives a zero-gradient boundary.
    /// </param>
    /// <exception cref="ArgumentNullException">
    /// Thrown when <paramref name="upstreamConcentration"/> or
    /// <paramref name="parameters"/> is <c>null</c>.
    /// </exception>
    /// <exception cref="ArgumentException">
    /// Thrown when <paramref name="dx"/> or <paramref name="dt"/> is not
    /// positive, when the reach holds fewer than two segments or the duration
    /// less than one time step, when either count exceeds the largest array
    /// length, when A is not positive, when D, QLin or QLout
    /// is negative, when the flow rate is negative at the upstream boundary or
    /// any segment centre, when AS is not positive while Alpha is non-zero, or
    /// when D is zero while <paramref name="downstreamDispersiveFlux"/> is
    /// non-zero.
    /// </exception>
    public Reach(
        double reachLength,
        double duration,
        double dt,
        double dx,
        double[] upstreamConcentration,
        ReachParameters parameters,
        double downstreamDispersiveFlux = 0)
    {
        ArgumentNullException.ThrowIfNull(upstreamConcentration);
        ArgumentNullException.ThrowIfNull(parameters);
        if (dx <= 0) throw new ArgumentException("dx must be positive.", nameof(dx));
        if (dt <= 0) throw new ArgumentException("dt must be positive.", nameof(dt));
        if (parameters.A <= 0) throw new ArgumentException("A must be positive.", nameof(parameters));
        if (parameters.D < 0) throw new ArgumentException("D must not be negative.", nameof(parameters));
        if (parameters.Q < 0) throw new ArgumentException("Q must not be negative.", nameof(parameters));
        if (parameters.QLin < 0) throw new ArgumentException("QLin must not be negative.", nameof(parameters));
        if (parameters.QLout < 0) throw new ArgumentException("QLout must not be negative.", nameof(parameters));
        if (parameters.Alpha != 0 && parameters.AS <= 0)
            throw new ArgumentException("AS must be positive when Alpha is non-zero.", nameof(parameters));
        if (downstreamDispersiveFlux != 0 && parameters.D == 0)
            throw new ArgumentException("D must be positive when the downstream dispersive flux is non-zero.", nameof(downstreamDispersiveFlux));

        (segmentCount, timeStepCount) = ReachGrid.For(reachLength, duration, dt, dx);
        if (segmentCount < 2)
            throw new ArgumentException("reachLength must hold at least two segments of length dx.", nameof(reachLength));
        if (timeStepCount < 1)
            throw new ArgumentException("duration must be at least one time step.", nameof(duration));

        ReachParameters p = parameters;
        this.upstreamConcentration = upstreamConcentration;

        // Flow rate at segment centres, Runkel and Broshears (1991) equation (31),
        // with equal segment lengths and uniform lateral inflow and outflow rates.
        double netLateralInflow = p.QLin - p.QLout;
        double[] flow = new double[segmentCount];
        for (int i = 0; i < segmentCount; i++)
        {
            flow[i] = p.Q + netLateralInflow * (i + 0.5) * dx;
        }
        if (flow[segmentCount - 1] < 0)
            throw new ArgumentException("QLout must not drain the flow rate below zero within the reach.", nameof(parameters));

        // Interior segments: Runkel (1998) equation (12).
        double[] adv = new double[segmentCount];
        double disp = p.D / (dx * dx);
        // Transport operator L[C] = lower*C[i-1] + diagonal*C[i] + upper*C[i+1].
        double[] lower = new double[segmentCount];
        double[] diagonal = new double[segmentCount];
        double[] upper = new double[segmentCount];
        for (int i = 0; i < segmentCount; i++)
        {
            adv[i] = flow[i] / (2 * p.A * dx);
            lower[i] = adv[i] + disp;
            diagonal[i] = -2 * disp;
            upper[i] = -adv[i] + disp;
        }

        // First segment: equations (B11) and (B14).
        //   advection  -(flow[0] / A dx) ((C[0] + C[1]) / 2 - Cbc)
        //   dispersion (D / dx²) (C[1] - 3 C[0] + 2 Cbc)
        lower[0] = 0;
        diagonal[0] = -adv[0] - 3 * disp;
        upper[0] = -adv[0] + disp;
        double upstreamOperatorWeight = 2 * adv[0] + 2 * disp;

        // Last segment: equations (B16)–(B18), with C[N] = C[N-1] + dx DSBOUND / D.
        //   advection  -(flow[N-1] / 2 A dx) (C[N-1] - C[N-2] + dx DSBOUND / D)
        //   dispersion DSBOUND / dx - (D / dx²) (C[N-1] - C[N-2])
        int last = segmentCount - 1;
        diagonal[last] = -adv[last] - disp;
        upper[last] = 0;
        double downstreamOperatorTerm = downstreamDispersiveFlux == 0
            ? 0
            : -flow[last] * downstreamDispersiveFlux / (2 * p.A * p.D) + downstreamDispersiveFlux / dx;

        // Decoupling constants, Runkel (1998) equations (25)–(27).
        double gamma = p.Alpha == 0 ? 0 : p.Alpha * dt * p.A / p.AS;
        double storageDenominator = 2 + gamma + dt * p.LambdaHatS + dt * p.LambdaS;
        double sedimentDenominator = 2 + dt * p.LambdaHat;
        storageOld = (2 - gamma - dt * p.LambdaHatS - dt * p.LambdaS) / storageDenominator;
        storageFromC = gamma / storageDenominator;
        storageTerm = 2 * dt * p.LambdaHatS * p.CHatS / storageDenominator;
        sedimentOld = (2 - dt * p.LambdaHat) / sedimentDenominator;
        sedimentFromC = dt * p.LambdaHat * p.Kd / sedimentDenominator;

        // Coefficient of C in F' (equation 29).
        double inflowCoefficient = p.QLin / p.A;
        double sorptionCoefficient = p.Rho * p.LambdaHat;
        double lossCoefficient = inflowCoefficient
            + p.Alpha * (1 - storageFromC)
            + sorptionCoefficient * (p.Kd - sedimentFromC)
            + p.Lambda;

        // Equation (17): the implicit half on the left, the explicit half
        // G[C, CS, CSed] (equation 15) and the known parts of equation (30)
        // on the right.
        double half = dt / 2;
        storageWeight = half * p.Alpha * (1 + storageOld);
        sedimentWeight = half * sorptionCoefficient * (1 + sedimentOld);
        sourceTerm = half * (2 * inflowCoefficient * p.CL + p.Alpha * storageTerm);
        upstreamWeight = half * upstreamOperatorWeight;
        downstreamTerm = dt * downstreamOperatorTerm;

        explicitLower = new double[segmentCount];
        explicitDiagonal = new double[segmentCount];
        explicitUpper = new double[segmentCount];
        implicitLower = new double[segmentCount];
        modifiedUpper = new double[segmentCount];
        reciprocalPivot = new double[segmentCount];
        for (int i = 0; i < segmentCount; i++)
        {
            explicitLower[i] = half * lower[i];
            explicitDiagonal[i] = 1 - half * (lossCoefficient - diagonal[i]);
            explicitUpper[i] = half * upper[i];

            double implicitDiagonal = 1 + half * (lossCoefficient - diagonal[i]);
            double implicitUpper = -half * upper[i];
            implicitLower[i] = -half * lower[i];
            double pivot = i == 0 ? implicitDiagonal : implicitDiagonal - implicitLower[i] * modifiedUpper[i - 1];
            reciprocalPivot[i] = 1 / pivot;
            modifiedUpper[i] = implicitUpper / pivot;
        }
    }

    /// <summary>Number of segments in the reach.</summary>
    public int SegmentCount => segmentCount;

    /// <summary>
    /// Number of time steps; time levels run from 0 to
    /// <see cref="TimeStepCount"/> inclusive.
    /// </summary>
    public int TimeStepCount => timeStepCount;

    /// <summary>
    /// Runs the simulation and returns solute concentrations at every
    /// segment and time level.
    /// </summary>
    /// <returns>
    /// A <see cref="SimulationResult"/> containing main-channel (C),
    /// storage-zone (CS) and streambed-sediment (CSed) concentrations at time
    /// levels 0 to <see cref="TimeStepCount"/>.
    /// </returns>
    public SimulationResult Simulate() =>
        Simulate(Enumerable.Range(0, timeStepCount + 1).ToArray());

    /// <summary>
    /// Runs the simulation up to the last requested time level and returns
    /// solute concentrations at every segment for the requested time levels
    /// only.
    /// </summary>
    /// <param name="timeLevels">
    /// Requested time levels <c>j</c> (time <c>j * dt</c>), strictly
    /// increasing, each between 0 and <see cref="TimeStepCount"/> inclusive.
    /// </param>
    /// <returns>
    /// A <see cref="SimulationResult"/> whose second index <c>k</c> is the
    /// time level <c>timeLevels[k]</c>.
    /// </returns>
    /// <exception cref="ArgumentNullException">
    /// Thrown when <paramref name="timeLevels"/> is <c>null</c>.
    /// </exception>
    /// <exception cref="ArgumentException">
    /// Thrown when a time level is out of range or the time levels are not
    /// strictly increasing.
    /// </exception>
    public SimulationResult Simulate(IReadOnlyList<int> timeLevels) =>
        Simulate(timeLevels, Enumerable.Range(0, segmentCount).ToArray());

    /// <summary>
    /// Runs the simulation up to the last requested time level and returns
    /// solute concentrations at the requested segments and time levels only.
    /// </summary>
    /// <param name="timeLevels">
    /// Requested time levels <c>j</c> (time <c>j * dt</c>), strictly
    /// increasing, each between 0 and <see cref="TimeStepCount"/> inclusive.
    /// </param>
    /// <param name="segments">
    /// Requested segment indices, each between 0 and
    /// <see cref="SegmentCount"/> - 1, in any order.
    /// </param>
    /// <returns>
    /// A <see cref="SimulationResult"/> whose first index <c>s</c> is the
    /// segment <c>segments[s]</c> and second index <c>k</c> the time level
    /// <c>timeLevels[k]</c>.
    /// </returns>
    /// <exception cref="ArgumentNullException">
    /// Thrown when <paramref name="timeLevels"/> or <paramref name="segments"/>
    /// is <c>null</c>.
    /// </exception>
    /// <exception cref="ArgumentException">
    /// Thrown when a time level or segment is out of range or the time levels
    /// are not strictly increasing.
    /// </exception>
    public SimulationResult Simulate(IReadOnlyList<int> timeLevels, IReadOnlyList<int> segments)
    {
        ArgumentNullException.ThrowIfNull(timeLevels);
        ArgumentNullException.ThrowIfNull(segments);
        for (int m = 0; m < timeLevels.Count; m++)
        {
            if (timeLevels[m] < 0 || timeLevels[m] > timeStepCount)
                throw new ArgumentException($"Time level {timeLevels[m]} is outside 0 to {timeStepCount}.", nameof(timeLevels));
            if (m > 0 && timeLevels[m] <= timeLevels[m - 1])
                throw new ArgumentException("Time levels must be strictly increasing.", nameof(timeLevels));
        }
        foreach (int segment in segments)
        {
            if (segment < 0 || segment >= segmentCount)
                throw new ArgumentException($"Segment {segment} is outside 0 to {segmentCount - 1}.", nameof(segments));
        }

        int[] outputTimeLevels = timeLevels.ToArray();
        int[] outputSegments = segments.ToArray();
        var resultC = new double[outputSegments.Length, outputTimeLevels.Length];
        var resultCS = new double[outputSegments.Length, outputTimeLevels.Length];
        var resultCSed = new double[outputSegments.Length, outputTimeLevels.Length];

        var current = new State(segmentCount);
        var next = new State(segmentCount);

        int k = 0;
        for (int j = 0; k < outputTimeLevels.Length; j++)
        {
            if (j > 0)
            {
                IncrementTimeForward(j - 1, current, next);
                (current, next) = (next, current);
            }
            if (outputTimeLevels[k] == j)
            {
                for (int s = 0; s < outputSegments.Length; s++)
                {
                    int i = outputSegments[s];
                    resultC[s, k] = current.C[i];
                    resultCS[s, k] = current.CS[i];
                    resultCSed[s, k] = current.CSed[i];
                }
                k++;
            }
        }

        return new SimulationResult(resultC, resultCS, resultCSed, outputSegments, outputTimeLevels);
    }

    /// <summary>Main-channel, storage-zone and streambed-sediment concentrations at one time level.</summary>
    private sealed class State(int segmentCount)
    {
        public readonly double[] C = new double[segmentCount];
        public readonly double[] CS = new double[segmentCount];
        public readonly double[] CSed = new double[segmentCount];
    }

    private double UpstreamConcentrationAt(int j) =>
        j < upstreamConcentration.Length ? upstreamConcentration[j] : 0;

    /// <summary>
    /// Advances <paramref name="current"/> at time level <paramref name="j"/>
    /// to <paramref name="next"/> at <paramref name="j"/> + 1. The forward
    /// sweep of the Thomas algorithm builds the right-hand side of equation
    /// (17) as it goes; the backward sweep finishes each C[i] and applies
    /// equations (25) and (26) to the same segment.
    /// </summary>
    private void IncrementTimeForward(int j, State current, State next)
    {
        int n = segmentCount;
        int last = n - 1;
        double[] c = current.C, cs = current.CS, cSed = current.CSed;
        double[] nextC = next.C, nextCS = next.CS, nextCSed = next.CSed;
        double[] exLower = explicitLower, exDiagonal = explicitDiagonal, exUpper = explicitUpper;
        double[] imLower = implicitLower, modUpper = modifiedUpper, recPivot = reciprocalPivot;
        double stoWeight = storageWeight, sedWeight = sedimentWeight, source = sourceTerm;

        double rhs = exDiagonal[0] * c[0] + exUpper[0] * c[1] + stoWeight * cs[0] + sedWeight * cSed[0] + source
                     + upstreamWeight * (UpstreamConcentrationAt(j) + UpstreamConcentrationAt(j + 1));
        nextC[0] = rhs * recPivot[0];
        for (int i = 1; i < last; i++)
        {
            rhs = exLower[i] * c[i - 1] + exDiagonal[i] * c[i] + exUpper[i] * c[i + 1]
                  + stoWeight * cs[i] + sedWeight * cSed[i] + source;
            nextC[i] = (rhs - imLower[i] * nextC[i - 1]) * recPivot[i];
        }
        rhs = exLower[last] * c[last - 1] + exDiagonal[last] * c[last]
              + stoWeight * cs[last] + sedWeight * cSed[last] + source + downstreamTerm;
        nextC[last] = (rhs - imLower[last] * nextC[last - 1]) * recPivot[last];

        double stoOld = storageOld, stoFromC = storageFromC, stoTerm = storageTerm;
        double sedOld = sedimentOld, sedFromC = sedimentFromC;
        for (int i = last; i >= 0; i--)
        {
            if (i < last) nextC[i] -= modUpper[i] * nextC[i + 1];
            double sum = c[i] + nextC[i];
            nextCS[i] = stoOld * cs[i] + stoFromC * sum + stoTerm;
            nextCSed[i] = sedOld * cSed[i] + sedFromC * sum;
        }
    }
}
