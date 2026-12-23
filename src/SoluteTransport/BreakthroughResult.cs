namespace SoluteTransport;

/// <summary>Output of <see cref="Breakthrough.Simulate"/>.</summary>
/// <param name="Grid">Grid of the request.</param>
/// <param name="Curves">
/// The breakthrough curves, or <c>null</c> when the grid exceeds
/// <see cref="BreakthroughRequest.MaxSegmentSteps"/>.
/// </param>
public record BreakthroughResult(ReachGrid Grid, BreakthroughCurves? Curves);

/// <summary>Concentration over time at each station.</summary>
/// <param name="Time">Simulation time of each sample (s).</param>
/// <param name="Stations">The evenly spaced stations, upstream to downstream, then the requested distances in order.</param>
public record BreakthroughCurves(double[] Time, StationCurves[] Stations);

/// <summary>Breakthrough curves at the segment that contains one station.</summary>
/// <param name="Distance">Distance of the station from the upstream boundary (m).</param>
/// <param name="SegmentCentre">Centre of the segment containing the station (m).</param>
/// <param name="MainChannel">Main-channel solute concentration at each sample (kg/m³).</param>
/// <param name="StorageZone">Storage-zone solute concentration at each sample (kg/m³).</param>
/// <param name="Sorbed">Solute concentration sorbed to the streambed sediment at each sample (kg/kg).</param>
public record StationCurves(
    double Distance,
    double SegmentCentre,
    double[] MainChannel,
    double[] StorageZone,
    double[] Sorbed);
