using SoluteTransport;

// ---------------------------------------------------------------------------
// Example: simulate a finite-duration load of a conservative tracer at the
// upstream boundary of a 50-metre reach for 1 hour.
// ---------------------------------------------------------------------------

const double reachLength = 50.0;  // m
const double duration = 3600.0;   // s
const double dt = 1.0;            // s  (time step)
const double dx = 0.5;            // m  (segment length)

// Upstream concentration: 1 kg/m³ for the first 600 s, then zero (a
// finite-duration load). One value per time level.
int timeStepCount = (int)(duration / dt);
double[] upstreamConcentration = new double[timeStepCount + 1];
for (int i = 0; i <= Math.Min(600, timeStepCount); i++)
{
    upstreamConcentration[i] = 1.0; // kg/m³
}

// Physical / chemical parameters
var parameters = new ReachParameters(
    A: 1.0,        // main-channel cross-sectional area (m²)
    AS: 0.1,       // storage-zone cross-sectional area (m²)
    CL: 0.0,       // lateral inflow solute concentration (kg/m³)
    D: 0.05,       // longitudinal dispersion coefficient (m²/s)
    Q: 0.5,        // flow rate at the upstream boundary (m³/s)
    QLin: 0.0,     // lateral inflow rate per unit length (m²/s)
    Alpha: 0.001,  // storage-zone exchange coefficient (1/s)
    CHatS: 0.0,    // background storage-zone solute concentration (kg/m³)
    Kd: 0.0,       // distribution coefficient (m³/kg)
    Lambda: 0.0,   // main-channel first-order decay coefficient (1/s)
    LambdaS: 0.0,  // storage-zone first-order decay coefficient (1/s)
    LambdaHat: 0.0,  // main-channel sorption rate coefficient (1/s)
    LambdaHatS: 0.0, // storage-zone sorption rate coefficient (1/s)
    Rho: 0.0,      // mass of accessible streambed sediment per volume of water (kg/m³)
    QLout: 0.0);   // lateral outflow rate per unit length (m²/s)

var reach = new Reach(reachLength, duration, dt, dx, upstreamConcentration, parameters);

Console.WriteLine("Running one-dimensional solute advection-dispersion simulation...");
Console.WriteLine($"  Reach length  : {reachLength} m");
Console.WriteLine($"  Duration      : {duration} s");
Console.WriteLine($"  Time step     : {dt} s");
Console.WriteLine($"  Segment length: {dx} m");
Console.WriteLine();

SimulationResult result = reach.Simulate();

// Print the main-channel concentration at the mid-point and downstream end
// every 300 s.
int midSegment = (int)(reachLength / dx / 2);
int lastSegment = (int)(reachLength / dx) - 1;

Console.WriteLine($"{"Time (s)",10}  {"C mid (kg/m³)",15}  {"C end (kg/m³)",15}");
Console.WriteLine(new string('-', 46));

for (int j = 0; j <= timeStepCount; j += 300)
{
    Console.WriteLine($"{j * dt,10:F0}  {result.C[midSegment, j],15:F6}  {result.C[lastSegment, j],15:F6}");
}

Console.WriteLine();
Console.WriteLine("Simulation complete.");
