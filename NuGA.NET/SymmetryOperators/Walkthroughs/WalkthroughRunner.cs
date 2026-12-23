namespace NuGA.NET.SymmetryOperators.Walkthroughs;

using System.Globalization;

/// <summary>
/// Entry point for the walkthroughs of "A Symmetry-Indexed Operator Theory for Vector-Valued Signals" (v4).
/// There is one walkthrough per section of Part III; each prints the identities of its theorem with the size
/// of their numerical error, so you can read the PDF, the C# and the output side by side.
/// <para>
/// Call <c>WalkthroughRunner.Run(args)</c> from Program.Main. With no arguments every walkthrough runs in
/// order; otherwise pass section numbers, e.g. <c>9 12</c>.
/// </para>
/// </summary>
public static class WalkthroughRunner
{
    /// <summary>The walkthroughs in reading order, keyed by PDF section.</summary>
    public static readonly IReadOnlyList<(string Section, string Title, Action Run)> All =
    [
        ("6-7", "Symmetry decides the operator class (Thm 1)",            S07_StructureTheorem.Run),
        ("8",   "Equivariant approximation (Thm 2)",                      S08_EquivariantApproximation.Run),
        ("9",   "Joint spectral theorem, 2-D DFT (Thm 3)",                S09_JointSpectralTheorem.Run),
        ("10",  "Hilbert transform as complex structure (Thm 4)",         S10_HilbertStructure.Run),
        ("11",  "Rotating frame and mirror coupling (Thm 5)",             S11_RotatingFrame.Run),
        ("12",  "Polarization decomposition (Thm 6)",                     S12_Polarization.Run),
        ("13",  "DFT rotor and sparse realization (Thms 7, 8)",           S13_DftRotorAndSparseRealization.Run),
        ("14",  "Invariants and sequence-domain filtering (Thm 9)",       S14_Invariants.Run),
        ("16",  "Unified framework (Thm 10, Prop 10.2)",                  S16_UnifiedFramework.Run),
        ("17",  "Dihedral symmetry: matrix-valued blocks (Thm 1, §17)",   S17_DihedralSymmetry.Run),
    ];

    public static void Run(params string[] sections)
    {
        CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
        var selected = sections.Length == 0
            ? All
            : All.Where(w => sections.Any(s => w.Section.Split('-').Contains(s) || w.Section == s)).ToList();
        foreach (var w in selected) w.Run();
    }
}
