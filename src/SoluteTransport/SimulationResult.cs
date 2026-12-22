namespace SoluteTransport;

/// <summary>
/// Concentrations at the output segments and output time levels of a
/// <see cref="Reach"/> simulation.
/// </summary>
/// <param name="C">
/// Main-channel solute concentration (kg/m³).
/// First index: output segment <c>s</c>, the segment <c>Segments[s]</c>,
/// centred at <c>(Segments[s] + 0.5) * dx</c> from the upstream boundary;
/// second index: output time level <c>k</c>, the time level
/// <c>TimeLevels[k]</c> (time <c>TimeLevels[k] * dt</c>).
/// </param>
/// <param name="CS">
/// Storage-zone solute concentration (kg/m³).
/// Indices identical to <paramref name="C"/>.
/// </param>
/// <param name="CSed">
/// Solute concentration sorbed to the streambed sediment (kg/kg).
/// Indices identical to <paramref name="C"/>.
/// </param>
/// <param name="Segments">The output segments, as segment indices.</param>
/// <param name="TimeLevels">The output time levels, strictly increasing.</param>
public record SimulationResult(double[,] C, double[,] CS, double[,] CSed, int[] Segments, int[] TimeLevels);
