namespace SoluteTransport;

/// <summary>
/// Simulates breakthrough curves, concentration over time, at stations along a
/// <see cref="Reach"/> for a pulse, step or slug source upstream.
/// </summary>
public static class Breakthrough
{
    /// <summary>Largest number of sampling intervals in the returned curves.</summary>
    public const int MaxTimeSamples = 1000;

    /// <summary>
    /// Runs the simulation and returns the curves at every station. Samples
    /// are evenly strided time levels from 0, ending at the last time level,
    /// at most <see cref="MaxTimeSamples"/> + 1 of them. A station outside the
    /// reach takes the nearest segment.
    /// </summary>
    /// <param name="request">Reach, grid, source and stations.</param>
    /// <exception cref="ArgumentNullException">
    /// Thrown when <paramref name="request"/> or its parameters are <c>null</c>.
    /// </exception>
    /// <exception cref="ArgumentException">
    /// Thrown when a value of the request is invalid, or for the reasons the
    /// <see cref="Reach"/> constructor gives.
    /// </exception>
    public static BreakthroughResult Simulate(BreakthroughRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        ArgumentNullException.ThrowIfNull(request.Parameters);
        ReachGrid grid = ValidatedGrid(request);
        if (grid.SegmentSteps > request.MaxSegmentSteps)
            return new BreakthroughResult(grid, null);

        var reach = new Reach(
            request.ReachLength,
            request.TotalDuration,
            request.Dt,
            request.Dx,
            UpstreamConcentrations(request, grid.TimeStepCount),
            request.Parameters);

        double[] distances = StationDistances(request);
        int[] segments = distances
            .Select(x => Math.Clamp((int)Math.Floor(x / request.Dx), 0, grid.SegmentCount - 1))
            .ToArray();
        SimulationResult result = reach.Simulate(SampledTimeLevels(grid.TimeStepCount), segments);

        double[] time = result.TimeLevels.Select(j => j * request.Dt).ToArray();
        StationCurves[] stations = distances
            .Select((distance, s) => new StationCurves(
                distance,
                (segments[s] + 0.5) * request.Dx,
                Row(result.C, s),
                Row(result.CS, s),
                Row(result.CSed, s)))
            .ToArray();
        return new BreakthroughResult(grid, new BreakthroughCurves(time, stations));
    }

    private static ReachGrid ValidatedGrid(BreakthroughRequest r)
    {
        Require(r.ReachLength > 0, "reachLength must be positive.");
        Require(r.TotalDuration > 0, "totalDuration must be positive.");
        Require(r.Dt > 0, "dt must be positive.");
        Require(r.Dx > 0, "dx must be positive.");
        Require(Enum.IsDefined(r.Source), "source must be a pulse, step or slug.");
        Require(r.Source != SourceMode.Pulse || r.PulseDuration >= 0, "pulseDuration must not be negative.");
        Require(r.Source != SourceMode.Slug || r.Parameters.Q > 0, "Q must be positive for a slug source.");
        Require(r.StationCount >= 0, "stationCount must not be negative.");
        Require(r.Stations is not null && r.StationCount + (long)r.Stations.Length > 0,
            "stations must hold at least one distance when stationCount is zero.");
        Require(r.Stations!.All(double.IsFinite), "stations must be finite distances.");

        ReachGrid grid = ReachGrid.For(r.ReachLength, r.TotalDuration, r.Dt, r.Dx);
        Require(grid.SegmentCount >= 2, "reachLength must hold at least two segments of length dx.");
        Require(grid.TimeStepCount >= 1, "totalDuration must be at least one time step.");
        return grid;
    }

    private static void Require(bool condition, string message)
    {
        if (!condition) throw new ArgumentException(message);
    }

    /// <summary>
    /// Upstream concentration at each time level. A step holds C0 throughout.
    /// A pulse of n = round(tau / dt) time steps holds C0 for levels 0 … n - 1
    /// and C0 / 2 at level n, so its advective inflow is Q C0 n dt; every
    /// other level is zero, so n = 0 injects nothing. A slug sets level 0
    /// only, to 2 M / (Q dt): the first time step's advective inflow,
    /// Q dt (Cbc[0] + Cbc[1]) / 2, carries mass M, and the dispersive exchange
    /// across the upstream face returns to zero net mass once Cbc is zero.
    /// </summary>
    private static double[] UpstreamConcentrations(BreakthroughRequest r, int timeStepCount)
    {
        double[] concentrations = new double[timeStepCount + 1];
        switch (r.Source)
        {
            case SourceMode.Step:
                Array.Fill(concentrations, r.UpstreamConcentration);
                break;
            case SourceMode.Pulse:
                int n = (int)Math.Round(r.PulseDuration / r.Dt);
                Array.Fill(concentrations, r.UpstreamConcentration, 0, Math.Min(n, concentrations.Length));
                if (n > 0 && n < concentrations.Length)
                    concentrations[n] = r.UpstreamConcentration / 2;
                break;
            case SourceMode.Slug:
                concentrations[0] = 2 * r.SlugMass / (r.Parameters.Q * r.Dt);
                break;
        }
        return concentrations;
    }

    private static double[] StationDistances(BreakthroughRequest r) =>
        Enumerable.Range(1, r.StationCount)
            .Select(k => r.ReachLength * k / r.StationCount)
            .Concat(r.Stations)
            .ToArray();

    private static List<int> SampledTimeLevels(int timeStepCount)
    {
        long stride = (timeStepCount + (long)MaxTimeSamples - 1) / MaxTimeSamples;
        var timeLevels = new List<int>();
        for (long j = 0; j < timeStepCount; j += stride)
            timeLevels.Add((int)j);
        timeLevels.Add(timeStepCount);
        return timeLevels;
    }

    private static double[] Row(double[,] values, int row)
    {
        double[] result = new double[values.GetLength(1)];
        for (int k = 0; k < result.Length; k++) result[k] = values[row, k];
        return result;
    }
}
