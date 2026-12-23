namespace SoluteTransport.Tests;

public class BreakthroughTests
{
    private static BreakthroughRequest BaseRequest() =>
        new(ReachLength: 10, TotalDuration: 40, Dt: 1, Dx: 1, Source: SourceMode.Pulse,
            UpstreamConcentration: 2, PulseDuration: 5, SlugMass: 3, StationCount: 2, Stations: [],
            Parameters: new ReachParameters(
                A: 1.0, AS: 0.1, CL: 0.0, D: 0.05, Q: 0.5, QLin: 0.0,
                Alpha: 0.001, CHatS: 0.0, Kd: 0.2, Lambda: 0.0, LambdaS: 0.0,
                LambdaHat: 0.01, LambdaHatS: 0.0, Rho: 1.5));

    private static double[] Repeat(double value, int count) => Enumerable.Repeat(value, count).ToArray();

    public static TheoryData<BreakthroughRequest, double[]> Sources() => new()
    {
        { BaseRequest(), [.. Repeat(2, 5), 1] },
        { BaseRequest() with { PulseDuration = 0.4 }, [] },
        { BaseRequest() with { PulseDuration = 1e300 }, Repeat(2, 41) },
        { BaseRequest() with { Source = SourceMode.Step }, Repeat(2, 41) },
        { BaseRequest() with { Source = SourceMode.Slug }, [2 * 3 / 0.5] },
    };

    [Theory]
    [MemberData(nameof(Sources))]
    public void Simulate_MatchesReach_WithTheSourcesUpstreamConcentration(
        BreakthroughRequest request, double[] upstreamConcentration)
    {
        BreakthroughCurves curves = Breakthrough.Simulate(request).Curves!;
        SimulationResult expected = new Reach(10, 40, 1, 1, upstreamConcentration, request.Parameters).Simulate();

        Assert.Equal(Enumerable.Range(0, 41).Select(j => (double)j), curves.Time);
        int[] segments = [5, 9];
        for (int s = 0; s < segments.Length; s++)
        {
            for (int k = 0; k <= 40; k++)
            {
                Assert.Equal(expected.C[segments[s], k], curves.Stations[s].MainChannel[k]);
                Assert.Equal(expected.CS[segments[s], k], curves.Stations[s].StorageZone[k]);
                Assert.Equal(expected.CSed[segments[s], k], curves.Stations[s].Sorbed[k]);
            }
        }
    }

    [Fact]
    public void Simulate_ReturnsEvenStationsThenRequestedOnes_ClampedToTheReach()
    {
        var request = BaseRequest() with { StationCount = 4, Stations = [3.2, -1, 99] };
        StationCurves[] stations = Breakthrough.Simulate(request).Curves!.Stations;

        Assert.Equal([2.5, 5, 7.5, 10, 3.2, -1, 99], stations.Select(s => s.Distance));
        Assert.Equal([2.5, 5.5, 7.5, 9.5, 3.5, 0.5, 9.5], stations.Select(s => s.SegmentCentre));
    }

    [Theory]
    [InlineData(1000, 1001, 1)]
    [InlineData(1001, 502, 2)]
    [InlineData(2500, 835, 3)]
    public void Simulate_StridesTimeLevels(int timeStepCount, int samples, double interval)
    {
        double[] time = Breakthrough.Simulate(BaseRequest() with { TotalDuration = timeStepCount }).Curves!.Time;

        Assert.Equal(samples, time.Length);
        Assert.Equal(interval, time[1]);
        Assert.Equal(timeStepCount, time[^1]);
    }

    [Theory]
    [InlineData(399, false)]
    [InlineData(400, true)]
    [InlineData(null, true)]
    public void Simulate_ReturnsCurves_OnlyWithinMaxSegmentSteps(int? maxSegmentSteps, bool simulated)
    {
        BreakthroughResult result = Breakthrough.Simulate(BaseRequest() with { MaxSegmentSteps = maxSegmentSteps });

        Assert.Equal(new ReachGrid(10, 40), result.Grid);
        Assert.Equal(400, result.Grid.SegmentSteps);
        Assert.Equal(simulated, result.Curves is not null);
    }

    [Fact]
    public void Simulate_ReportsTheReachsGrid_WhenACountRoundsFromAHalf()
    {
        var request = BaseRequest() with { ReachLength = 10.5, TotalDuration = 41.5 };
        var reach = new Reach(10.5, 41.5, 1, 1, [], request.Parameters);

        Assert.Equal(new ReachGrid(10, 42), Breakthrough.Simulate(request).Grid);
        Assert.Equal(10, reach.SegmentCount);
        Assert.Equal(42, reach.TimeStepCount);
    }

    public static TheoryData<BreakthroughRequest, string> InvalidRequests() => new()
    {
        { BaseRequest() with { ReachLength = 0 }, "reachLength must be positive." },
        { BaseRequest() with { TotalDuration = double.NaN }, "totalDuration must be positive." },
        { BaseRequest() with { Dt = 0 }, "dt must be positive." },
        { BaseRequest() with { Dx = -1 }, "dx must be positive." },
        { BaseRequest() with { Source = (SourceMode)7 }, "source must be a pulse, step or slug." },
        { BaseRequest() with { PulseDuration = -1 }, "pulseDuration must not be negative." },
        { BaseRequest() with { Source = SourceMode.Slug, Parameters = BaseRequest().Parameters with { Q = 0 } },
            "Q must be positive for a slug source." },
        { BaseRequest() with { StationCount = -1 }, "stationCount must not be negative." },
        { BaseRequest() with { StationCount = 0 }, "stations must hold at least one distance when stationCount is zero." },
        { BaseRequest() with { Stations = [double.NaN] }, "stations must be finite distances." },
        { BaseRequest() with { Dx = 9 }, "reachLength must hold at least two segments of length dx." },
        { BaseRequest() with { Dt = 100 }, "totalDuration must be at least one time step." },
        { BaseRequest() with { Dx = 1e-300 }, "The reach must hold at most" },
        { BaseRequest() with { Dt = 1e-300 }, "The duration must hold at most" },
    };

    [Theory]
    [MemberData(nameof(InvalidRequests))]
    public void Simulate_ThrowsArgumentException_WhenRequestIsInvalid(BreakthroughRequest request, string message)
    {
        var exception = Assert.Throws<ArgumentException>(() => Breakthrough.Simulate(request));
        Assert.StartsWith(message, exception.Message);
    }
}
