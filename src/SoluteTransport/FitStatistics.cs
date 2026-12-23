namespace SoluteTransport;

/// <summary>One observed concentration.</summary>
/// <param name="Time">Time (s).</param>
/// <param name="Concentration">Concentration (kg/m³).</param>
public record ObservedPoint(double Time, double Concentration);

/// <summary>How well a model curve fits observed concentrations.</summary>
/// <param name="Compared">Number of observed points inside the simulated time span.</param>
/// <param name="Rmse">Root-mean-square error (kg/m³).</param>
/// <param name="Nse">
/// Nash–Sutcliffe efficiency: 1 is a perfect fit, 0 no better than the observed
/// mean. <c>null</c> when the compared observations are all equal.
/// </param>
public record FitStatistics(int Compared, double Rmse, double? Nse)
{
    /// <summary>
    /// Compares observed points with a model curve, interpolating the model
    /// linearly in time. Points outside the curve's time span are left out.
    /// </summary>
    /// <param name="points">Observed points, in any order.</param>
    /// <param name="time">Time of each model sample (s), strictly increasing; at least two.</param>
    /// <param name="model">Model concentration at each sample (kg/m³).</param>
    /// <returns>The statistics, or <c>null</c> when no point lies in the time span.</returns>
    /// <exception cref="ArgumentNullException">Thrown when an argument is <c>null</c>.</exception>
    /// <exception cref="ArgumentException">
    /// Thrown when <paramref name="time"/> holds fewer than two samples or
    /// <paramref name="model"/> differs from it in length.
    /// </exception>
    public static FitStatistics? Compare(IReadOnlyList<ObservedPoint> points, double[] time, double[] model)
    {
        ArgumentNullException.ThrowIfNull(points);
        ArgumentNullException.ThrowIfNull(time);
        ArgumentNullException.ThrowIfNull(model);
        if (time.Length < 2) throw new ArgumentException("time must hold at least two samples.", nameof(time));
        if (model.Length != time.Length)
            throw new ArgumentException("model must hold one concentration per time.", nameof(model));

        ObservedPoint[] compared = points.Where(p => p.Time >= time[0] && p.Time <= time[^1]).ToArray();
        if (compared.Length == 0) return null;

        double mean = compared.Sum(p => p.Concentration) / compared.Length;
        double squaredError = 0;
        double squaredDeviation = 0;
        foreach (ObservedPoint p in compared)
        {
            double error = p.Concentration - Interpolate(time, model, p.Time);
            double deviation = p.Concentration - mean;
            squaredError += error * error;
            squaredDeviation += deviation * deviation;
        }
        return new FitStatistics(
            compared.Length,
            Math.Sqrt(squaredError / compared.Length),
            squaredDeviation > 0 ? 1 - squaredError / squaredDeviation : null);
    }

    private static double Interpolate(double[] time, double[] values, double t)
    {
        int found = Array.BinarySearch(time, t);
        if (found >= 0) return values[found];
        int upper = ~found;
        double fraction = (t - time[upper - 1]) / (time[upper] - time[upper - 1]);
        return values[upper - 1] + fraction * (values[upper] - values[upper - 1]);
    }
}
