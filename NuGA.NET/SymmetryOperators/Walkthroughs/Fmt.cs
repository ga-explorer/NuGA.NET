using System.Globalization;
using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Console layout and seeded random inputs shared by the walkthroughs. This is the only helper the walkthroughs
/// add; all of the mathematics is done by the NuGA.NET.SymmetryOperators library.
/// </summary>
internal static class Fmt
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    /// <summary>Scientific notation for errors, e.g. 3.1e-16.</summary>
    public static string E(double x) => x.ToString("0.0e+00", Inv);

    /// <summary>Fixed notation with the given number of decimals.</summary>
    public static string F(double x, int decimals = 4) => x.ToString("F" + decimals, Inv);

    public static string C(Complex z, int decimals = 4) =>
        $"{F(z.Real, decimals)}{(z.Imaginary < 0 ? " - " : " + ")}{F(Math.Abs(z.Imaginary), decimals)}j";

    public static string V(IEnumerable<double> v, int decimals = 3) => "(" + string.Join(", ", v.Select(x => F(x, decimals))) + ")";

    public static string V(IEnumerable<Complex> v, int decimals = 3) => "(" + string.Join(", ", v.Select(x => C(x, decimals))) + ")";

    public static void Chapter(string section, string title)
    {
        Console.WriteLine();
        Console.WriteLine(new string('=', 100));
        Console.WriteLine($" PDF §{section}. {title}");
        Console.WriteLine(new string('=', 100));
    }

    public static void Section(string title)
    {
        Console.WriteLine();
        Console.WriteLine($"--- {title}");
    }

    public static void Line(string text) => Console.WriteLine("    " + text);

    /// <summary>Prints an identity and the size of its numerical error.</summary>
    public static void Check(string what, double error) => Console.WriteLine($"    {what,-72} {E(error)}");

    /// <summary>Prints a quantity that is NOT expected to be zero.</summary>
    public static void Value(string what, string value) => Console.WriteLine($"    {what,-72} {value}");

    public static void Matrix(Matrix<double> m, int decimals = 3, string indent = "      ")
    {
        for (var i = 0; i < m.RowCount; i++)
        {
            var row = Enumerable.Range(0, m.ColumnCount)
                .Select(j => Math.Abs(m[i, j]) < 1e-12 ? "0".PadLeft(decimals + 4) : F(m[i, j], decimals).PadLeft(decimals + 4));
            Console.WriteLine(indent + string.Join(" ", row));
        }
    }

    // ------------------------------------------------------------------ seeded random inputs

    /// <summary>A d×d (or r×c) matrix of standard normal entries.</summary>
    public static Matrix<double> RandomMatrix(Random rng, int rows, int cols) =>
        Matrix<double>.Build.Dense(rows, cols, (_, _) => PeriodicVectorSignal.NextGaussian(rng));

    /// <summary>A vector of standard complex normal entries.</summary>
    public static Vector<Complex> RandomPhasor(Random rng, int n) => PhasorVector.Random(n, rng).ToVector();

    public static double Median(IEnumerable<double> values)
    {
        var s = values.OrderBy(v => v).ToList();
        return s.Count % 2 == 1 ? s[s.Count / 2] : 0.5 * (s[s.Count / 2 - 1] + s[s.Count / 2]);
    }
}
