namespace SoluteTransport;

/// <summary>Upstream source of a breakthrough simulation.</summary>
public enum SourceMode
{
    /// <summary>A constant concentration held from t = 0 for a set duration, then zero.</summary>
    Pulse,

    /// <summary>A constant concentration switched on at t = 0 and held.</summary>
    Step,

    /// <summary>A mass injected during the first time step.</summary>
    Slug,
}

/// <summary>Input of <see cref="Breakthrough.Simulate"/>.</summary>
/// <param name="ReachLength">Length of the reach (m).</param>
/// <param name="TotalDuration">Simulation duration (s).</param>
/// <param name="Dt">Time step (s).</param>
/// <param name="Dx">Segment length (m).</param>
/// <param name="Source">Upstream source.</param>
/// <param name="UpstreamConcentration">Upstream concentration of a pulse or step source (kg/m³).</param>
/// <param name="PulseDuration">Injection duration of a pulse source (s); rounded to a whole number of time steps.</param>
/// <param name="SlugMass">Solute mass of a slug source (kg).</param>
/// <param name="StationCount">
/// Number of evenly spaced stations <c>n</c>, at <c>ReachLength * k / n</c> for <c>k</c> = 1 … <c>n</c>.
/// </param>
/// <param name="Stations">Distances of further stations from the upstream boundary (m).</param>
/// <param name="Parameters">Physical and chemical parameters of the reach.</param>
/// <param name="MaxSegmentSteps">
/// Largest <see cref="ReachGrid.SegmentSteps"/> to simulate; a larger grid is
/// reported without curves. <c>null</c> simulates any grid.
/// </param>
public record BreakthroughRequest(
    double ReachLength,
    double TotalDuration,
    double Dt,
    double Dx,
    SourceMode Source,
    double UpstreamConcentration,
    double PulseDuration,
    double SlugMass,
    int StationCount,
    double[] Stations,
    ReachParameters Parameters,
    long? MaxSegmentSteps = null);
