namespace SoluteTransport;

/// <summary>Finite-difference grid of a <see cref="Reach"/> simulation.</summary>
/// <param name="SegmentCount">Number of segments in the reach.</param>
/// <param name="TimeStepCount">Number of time steps.</param>
public record ReachGrid(int SegmentCount, int TimeStepCount)
{
    // The largest count that leaves room for one value per time level.
    private static readonly int MaxCount = Array.MaxLength - 1;

    /// <summary>Segments times time steps, which a simulation's run time is proportional to.</summary>
    public long SegmentSteps => (long)SegmentCount * TimeStepCount;

    /// <summary>
    /// The grid of a reach and duration, each rounded to a whole number of
    /// steps, halves to even.
    /// </summary>
    /// <param name="reachLength">Length of the reach (m).</param>
    /// <param name="duration">Simulation duration (s).</param>
    /// <param name="dt">Time step (s).</param>
    /// <param name="dx">Segment length (m).</param>
    /// <exception cref="ArgumentException">
    /// Thrown when either count exceeds the largest array length.
    /// </exception>
    public static ReachGrid For(double reachLength, double duration, double dt, double dx)
    {
        double segmentCount = Math.Round(reachLength / dx);
        double timeStepCount = Math.Round(duration / dt);
        if (segmentCount > MaxCount)
            throw new ArgumentException($"The reach must hold at most {MaxCount} segments of length dx.", nameof(dx));
        if (timeStepCount > MaxCount)
            throw new ArgumentException($"The duration must hold at most {MaxCount} time steps.", nameof(dt));
        return new ReachGrid((int)segmentCount, (int)timeStepCount);
    }
}
