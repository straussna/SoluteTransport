using SoluteTransport;

namespace SoluteTransport.Tests;

public class ReachParametersTests
{
    [Fact]
    public void Constructor_SetsAllProperties()
    {
        var p = new ReachParameters(
            A: 1.0, AS: 0.5, CL: 0.1, D: 0.05, Q: 1.0, QLin: 0.0,
            Alpha: 0.001, CHatS: 0.0, Kd: 0.0, Lambda: 0.0, LambdaS: 0.0,
            LambdaHat: 0.0, LambdaHatS: 0.0, Rho: 0.0);

        Assert.Equal(1.0, p.A);
        Assert.Equal(0.5, p.AS);
        Assert.Equal(0.1, p.CL);
        Assert.Equal(0.05, p.D);
        Assert.Equal(1.0, p.Q);
        Assert.Equal(0.0, p.QLin);
        Assert.Equal(0.001, p.Alpha);
    }
}

public class ReachTests
{
    // ------------------------------------------------------------------
    // Helper: builds a minimal valid ReachParameters record.
    // ------------------------------------------------------------------
    private static ReachParameters BaseParameters() =>
        new(A: 1.0, AS: 0.1, CL: 0.0, D: 0.05, Q: 0.5, QLin: 0.0,
            Alpha: 0.001, CHatS: 0.0, Kd: 0.0, Lambda: 0.0, LambdaS: 0.0,
            LambdaHat: 0.0, LambdaHatS: 0.0, Rho: 0.0);

    // ------------------------------------------------------------------
    // Construction / argument validation
    // ------------------------------------------------------------------

    [Fact]
    public void Constructor_ThrowsArgumentNullException_WhenUpstreamConcentrationIsNull()
    {
        Assert.Throws<ArgumentNullException>(() =>
            new Reach(10, 10, 1, 1, null!, BaseParameters()));
    }

    [Fact]
    public void Constructor_ThrowsArgumentNullException_WhenParametersIsNull()
    {
        Assert.Throws<ArgumentNullException>(() =>
            new Reach(10, 10, 1, 1, [], null!));
    }

    [Theory]
    [InlineData(0)]
    [InlineData(-1)]
    public void Constructor_ThrowsArgumentException_WhenDxIsNotPositive(double dx)
    {
        Assert.Throws<ArgumentException>(() =>
            new Reach(10, 10, 1, dx, [], BaseParameters()));
    }

    [Theory]
    [InlineData(0)]
    [InlineData(-1)]
    public void Constructor_ThrowsArgumentException_WhenDtIsNotPositive(double dt)
    {
        Assert.Throws<ArgumentException>(() =>
            new Reach(10, 10, dt, 1, [], BaseParameters()));
    }

    [Fact]
    public void Constructor_ThrowsArgumentException_WhenAIsZero()
    {
        var p = BaseParameters() with { A = 0 };
        Assert.Throws<ArgumentException>(() =>
            new Reach(10, 10, 1, 1, [], p));
    }

    [Fact]
    public void Constructor_ThrowsArgumentException_WhenASIsZeroWithExchange()
    {
        var p = BaseParameters() with { AS = 0 };
        Assert.Throws<ArgumentException>(() =>
            new Reach(10, 10, 1, 1, [], p));
    }

    [Fact]
    public void Constructor_AcceptsZeroAS_WithoutExchange()
    {
        var p = BaseParameters() with { AS = 0, Alpha = 0 };
        var result = new Reach(10, 10, 1, 1, [1.0], p).Simulate();
        Assert.All(result.C.Cast<double>(), v => Assert.True(double.IsFinite(v)));
    }

    [Theory]
    [InlineData(1.0)]
    [InlineData(1.4)]
    public void Constructor_ThrowsArgumentException_WhenFewerThanTwoSegments(double reachLength)
    {
        Assert.Throws<ArgumentException>(() =>
            new Reach(reachLength, 10, 1, 1, [], BaseParameters()));
    }

    [Fact]
    public void Constructor_ThrowsArgumentException_WhenDownstreamDispersiveFluxWithoutDispersion()
    {
        var p = BaseParameters() with { D = 0 };
        Assert.Throws<ArgumentException>(() =>
            new Reach(10, 10, 1, 1, [], p, downstreamDispersiveFlux: 0.1));
    }

    [Theory]
    [InlineData(-0.1, 0.0, 0.0)]
    [InlineData(0.5, -0.01, 0.0)]
    [InlineData(0.5, 0.0, -0.01)]
    public void Constructor_ThrowsArgumentException_WhenFlowIsNegative(double q, double qLin, double qLout)
    {
        var p = BaseParameters() with { Q = q, QLin = qLin, QLout = qLout };
        Assert.Throws<ArgumentException>(() =>
            new Reach(10, 10, 1, 1, [], p));
    }

    [Fact]
    public void Constructor_ThrowsArgumentException_WhenOutflowDrainsReach()
    {
        // The flow rate at the last segment centre is 0.5 - 0.06 * 9.5 < 0.
        var p = BaseParameters() with { QLout = 0.06 };
        Assert.Throws<ArgumentException>(() =>
            new Reach(10, 10, 1, 1, [], p));
    }

    // ------------------------------------------------------------------
    // Simulate – basic sanity checks
    // ------------------------------------------------------------------

    [Fact]
    public void Simulate_ReturnsResult_WithExpectedDimensions()
    {
        double reachLength = 10.0;
        double duration = 10.0;
        double dt = 1.0;
        double dx = 1.0;

        int segmentCount = (int)(reachLength / dx);
        int timeLevelCount = (int)(duration / dt) + 1;

        double[] upstreamConcentration = new double[timeLevelCount];
        var reach = new Reach(reachLength, duration, dt, dx, upstreamConcentration, BaseParameters());

        SimulationResult result = reach.Simulate();

        Assert.Equal(segmentCount, result.C.GetLength(0));
        Assert.Equal(timeLevelCount, result.C.GetLength(1));
        Assert.Equal(segmentCount, result.CS.GetLength(0));
        Assert.Equal(timeLevelCount, result.CS.GetLength(1));
        Assert.Equal(segmentCount, result.CSed.GetLength(0));
        Assert.Equal(timeLevelCount, result.CSed.GetLength(1));
    }

    [Fact]
    public void Simulate_AllZeroConcentrations_WhenNoUpstreamConcentrationAndNoTransport()
    {
        var inertParameters = new ReachParameters(
            A: 1.0, AS: 0.1, CL: 0.0, D: 0.0, Q: 0.0, QLin: 0.0,
            Alpha: 0.0, CHatS: 0.0, Kd: 0.0, Lambda: 0.0, LambdaS: 0.0,
            LambdaHat: 0.0, LambdaHatS: 0.0, Rho: 0.0);

        double[] upstreamConcentration = new double[100]; // all zeros
        var reach = new Reach(10, 100, 1, 1, upstreamConcentration, inertParameters);

        SimulationResult result = reach.Simulate();

        for (int i = 0; i < result.C.GetLength(0); i++)
        {
            for (int j = 0; j < result.C.GetLength(1); j++)
            {
                Assert.Equal(0.0, result.C[i, j]);
                Assert.Equal(0.0, result.CS[i, j]);
                Assert.Equal(0.0, result.CSed[i, j]);
            }
        }
    }

    [Fact]
    public void Simulate_UpstreamConcentration_PropagatesDownstream()
    {
        double reachLength = 10.0;
        double duration = 200.0;
        double dt = 0.5;
        double dx = 1.0;

        int timeStepCount = (int)(duration / dt);

        // Apply a constant upstream concentration of 1 kg/m³ for the full simulation
        double[] upstreamConcentration = Enumerable.Repeat(1.0, timeStepCount).ToArray();

        var reach = new Reach(reachLength, duration, dt, dx, upstreamConcentration, BaseParameters());
        SimulationResult result = reach.Simulate();

        // The concentration at the last segment at the final time level should
        // be positive because the tracer has had time to travel downstream.
        int lastSegment = (int)(reachLength / dx) - 1;
        int lastTimeLevel = timeStepCount;
        Assert.True(result.C[lastSegment, lastTimeLevel] > 0.0,
            $"Expected concentration > 0 at downstream end, got {result.C[lastSegment, lastTimeLevel]}");
    }

    [Fact]
    public void Simulate_ConcentrationRemainsFinite()
    {
        double reachLength = 20.0;
        double duration = 100.0;
        double dt = 0.5;
        double dx = 1.0;

        int timeStepCount = (int)(duration / dt);
        double[] upstreamConcentration = Enumerable.Repeat(1.0, timeStepCount).ToArray();

        var reach = new Reach(reachLength, duration, dt, dx, upstreamConcentration, BaseParameters());
        SimulationResult result = reach.Simulate();

        for (int i = 0; i < result.C.GetLength(0); i++)
        {
            for (int j = 0; j < result.C.GetLength(1); j++)
            {
                Assert.False(double.IsNaN(result.C[i, j]), $"C[{i},{j}] is NaN");
                Assert.False(double.IsInfinity(result.C[i, j]), $"C[{i},{j}] is Infinity");
            }
        }
    }

    [Fact]
    public void Simulate_ConcentrationRemainsNonNegative_WithPositiveUpstreamConcentration()
    {
        double reachLength = 20.0;
        double duration = 100.0;
        double dt = 0.5;
        double dx = 1.0;

        int timeStepCount = (int)(duration / dt);
        double[] upstreamConcentration = Enumerable.Repeat(1.0, timeStepCount).ToArray();

        // Segment Peclet number Q dx / (A D) = 1, below the limit of 2 for
        // non-oscillating centred differences.
        var p = BaseParameters() with { D = 0.5 };
        var reach = new Reach(reachLength, duration, dt, dx, upstreamConcentration, p);
        SimulationResult result = reach.Simulate();

        for (int i = 0; i < result.C.GetLength(0); i++)
        {
            for (int j = 0; j < result.C.GetLength(1); j++)
            {
                Assert.True(result.C[i, j] >= 0.0,
                    $"C[{i},{j}] = {result.C[i, j]} is negative");
            }
        }
    }

    [Fact]
    public void Simulate_ShortUpstreamConcentration_PadsWithZero()
    {
        double reachLength = 10.0;
        double duration = 100.0;
        double dt = 1.0;
        double dx = 1.0;
        int timeStepCount = (int)(duration / dt);

        // Only supply 10 time levels of upstream concentration (less than timeStepCount + 1)
        double[] shortUpstreamConcentration = Enumerable.Repeat(1.0, 10).ToArray();
        double[] paddedUpstreamConcentration = new double[timeStepCount + 1];
        Array.Fill(paddedUpstreamConcentration, 1.0, 0, 10);

        SimulationResult shortResult = new Reach(reachLength, duration, dt, dx, shortUpstreamConcentration, BaseParameters())
            .Simulate();
        SimulationResult paddedResult = new Reach(reachLength, duration, dt, dx, paddedUpstreamConcentration, BaseParameters())
            .Simulate();

        Assert.Equal(paddedResult.C.Cast<double>(), shortResult.C.Cast<double>());
    }

    [Fact]
    public void Simulate_RequestedTimeLevels_MatchFullSimulation()
    {
        var p = BaseParameters() with { Kd = 0.2, LambdaHat = 0.01, Rho = 1.5 };
        var reach = new Reach(20, 200, 1, 0.5, [1.0, 1.0, 1.0, 0.5], p);
        int[] timeLevels = [0, 7, 150, 200];

        SimulationResult full = reach.Simulate();
        SimulationResult requested = reach.Simulate(timeLevels);

        Assert.Equal(timeLevels, requested.TimeLevels);
        Assert.Equal(Enumerable.Range(0, 201), full.TimeLevels);
        Assert.Equal(timeLevels.Length, requested.C.GetLength(1));
        for (int k = 0; k < timeLevels.Length; k++)
        {
            for (int i = 0; i < reach.SegmentCount; i++)
            {
                Assert.Equal(full.C[i, timeLevels[k]], requested.C[i, k]);
                Assert.Equal(full.CS[i, timeLevels[k]], requested.CS[i, k]);
                Assert.Equal(full.CSed[i, timeLevels[k]], requested.CSed[i, k]);
            }
        }
    }

    [Fact]
    public void Simulate_RequestedSegments_MatchFullSimulation()
    {
        var p = BaseParameters() with { Kd = 0.2, LambdaHat = 0.01, Rho = 1.5 };
        var reach = new Reach(20, 200, 1, 0.5, [1.0, 1.0, 1.0, 0.5], p);
        int[] timeLevels = [0, 7, 150, 200];
        int[] segments = [39, 0, 12, 12];

        SimulationResult full = reach.Simulate(timeLevels);
        SimulationResult requested = reach.Simulate(timeLevels, segments);

        Assert.Equal(segments, requested.Segments);
        Assert.Equal(Enumerable.Range(0, reach.SegmentCount), full.Segments);
        Assert.Equal(segments.Length, requested.C.GetLength(0));
        for (int s = 0; s < segments.Length; s++)
        {
            for (int k = 0; k < timeLevels.Length; k++)
            {
                Assert.Equal(full.C[segments[s], k], requested.C[s, k]);
                Assert.Equal(full.CS[segments[s], k], requested.CS[s, k]);
                Assert.Equal(full.CSed[segments[s], k], requested.CSed[s, k]);
            }
        }
    }

    [Theory]
    [InlineData(-1)]
    [InlineData(40)]
    public void Simulate_ThrowsArgumentException_WhenSegmentOutOfRange(int segment)
    {
        var reach = new Reach(20, 10, 1, 0.5, [1.0], BaseParameters());
        Assert.Throws<ArgumentException>(() => reach.Simulate([10], [segment]));
    }

    [Fact]
    public void Simulate_RepeatedSimulations_GiveIdenticalResults()
    {
        var reach = new Reach(10, 50, 1, 1, [1.0], BaseParameters());
        Assert.Equal(
            reach.Simulate().C.Cast<double>(),
            reach.Simulate().C.Cast<double>());
    }

    [Theory]
    [InlineData(new[] { -1 })]
    [InlineData(new[] { 51 })]
    [InlineData(new[] { 5, 5 })]
    [InlineData(new[] { 10, 3 })]
    public void Simulate_ThrowsArgumentException_WhenTimeLevelsInvalid(int[] timeLevels)
    {
        var reach = new Reach(10, 50, 1, 1, [], BaseParameters());
        Assert.Throws<ArgumentException>(() => reach.Simulate(timeLevels));
    }
}
