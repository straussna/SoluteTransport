namespace SoluteTransport.Tests;

public class FitStatisticsTests
{
    private static readonly double[] Time = [0, 10, 20];
    private static readonly double[] Model = [0, 1, 4];

    [Fact]
    public void Compare_InterpolatesTheModel_AndLeavesOutPointsBeyondItsTimeSpan()
    {
        // Model at 15 s, 0 s and 20 s: 2.5, 0 and 4, so the errors are 0.5, 0 and -1.
        FitStatistics fit = FitStatistics.Compare(
            [new(15, 3), new(0, 0), new(20, 3), new(-1, 50), new(21, 50)], Time, Model)!;

        Assert.Equal(3, fit.Compared);
        Assert.Equal(Math.Sqrt(1.25 / 3), fit.Rmse, 12);
        Assert.Equal(1 - 1.25 / 6, fit.Nse!.Value, 12);
    }

    [Fact]
    public void Compare_HasNoEfficiency_WhenObservationsAreEqual()
    {
        FitStatistics fit = FitStatistics.Compare([new(0, 1), new(10, 1)], Time, Model)!;

        Assert.Equal(Math.Sqrt(0.5), fit.Rmse, 12);
        Assert.Null(fit.Nse);
    }

    [Fact]
    public void Compare_ReturnsNull_WhenNoPointIsInTheTimeSpan() =>
        Assert.Null(FitStatistics.Compare([new(30, 1)], Time, Model));

    [Fact]
    public void Compare_ThrowsArgumentException_WhenSeriesAreInvalid()
    {
        Assert.Throws<ArgumentException>(() => FitStatistics.Compare([], [0], [0]));
        Assert.Throws<ArgumentException>(() => FitStatistics.Compare([], Time, [0, 1]));
    }
}
