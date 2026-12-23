using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.SymmetryOperators.Transforms;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.SymmetryOperators;

/// <summary>
/// The Algebraic Signal Processing signal model (𝒜, ℳ, Φ) of Püschel and Moura, instantiated by a choice of
/// symmetry G on the periodic signal space 𝒮 = L²(ℤ_T; ℝᴺ) — the paper's organizing principle in one object.
/// <list type="table">
/// <listheader><term>ASP</term><description>Here</description></listheader>
/// <item><term>Signal module ℳ, coordinate map Φ</term>
/// <description><see cref="PeriodicVectorSignal"/>: flat arrays of T·N reals, Φ = identity (§6).</description></item>
/// <item><term>Shift(s)</term><description>The generators of G (<see cref="Symmetry"/>).</description></item>
/// <item><term>Filter algebra 𝒜</term><description>The commutant 𝒜(G) (<see cref="Filters"/>; Axiom, §6).</description></item>
/// <item><term>Spectrum</term><description>The isotypic blocks of G (Theorem 1).</description></item>
/// <item><term>Fourier transform</term><description>For ℤₙ × ℤ_T: the 2-D DFT (<see cref="Fourier"/>, Theorem 3).</description></item>
/// <item><term>Frequency response</term><description>One matrix over ℝ, ℂ, ℍ per block and frequency; for ℤₙ × ℤ_T the
/// surface H(k, m) (<see cref="FrequencyResponse"/>).</description></item>
/// <item><term>(new) distance to the model</term><description>ρ_G (<see cref="Rho"/>, Theorem 2).</description></item>
/// </list>
/// </summary>
public sealed class SymmetrySignalModel
{
    /// <summary>A model for an arbitrary symmetry acting on 𝒮.</summary>
    public SymmetrySignalModel(ISymmetryGroup symmetry, int period, int channels)
    {
        if (symmetry.Dimension != period * channels)
            throw new ArgumentException("The symmetry must act on the signal space of dimension T·N.");

        Symmetry = symmetry;
        Period = period;
        Channels = channels;
        Filters = new OperatorClass(symmetry);
    }

    /// <summary>
    /// The model of balanced periodic polyphase signals: G = ℤₙ (cyclic channel shift) × ℤ_T (time shifts). Its
    /// filters are the 2-D circular convolutions and its Fourier transform is the 2-D DFT (Table 4, row 5).
    /// </summary>
    public static SymmetrySignalModel CyclicPeriodic(int channels, int period) =>
        new(SymmetryGroups.ChannelAndTime(SymmetryGroups.CyclicChannelShift(channels), period), period, channels)
        {
            IsCyclicPeriodic = true,
        };

    /// <summary>The symmetry G.</summary>
    public ISymmetryGroup Symmetry { get; }

    /// <summary>T.</summary>
    public int Period { get; }

    /// <summary>N.</summary>
    public int Channels { get; }

    /// <summary>The filter algebra 𝒜(G).</summary>
    public OperatorClass Filters { get; }

    /// <summary>True for the ℤₙ × ℤ_T model, where <see cref="Fourier"/> and <see cref="FrequencyResponse"/> apply.</summary>
    public bool IsCyclicPeriodic { get; private init; }

    /// <summary>Is A (a (T·N) × (T·N) matrix) a filter of this model?</summary>
    public bool IsFilter(Matrix<double> a, double tolerance = 1e-10) => Filters.Contains(a, tolerance);

    /// <summary>The best filter approximating A, 𝒫_G(A) (Theorem 2).</summary>
    public Matrix<double> NearestFilter(Matrix<double> a) => Symmetry.Average(a);

    /// <summary>ρ_G(A), the relative distance of A from the filter algebra (Theorem 2).</summary>
    public double Rho(Matrix<double> a) => EquivariantProjection.Rho(a, Symmetry);

    /// <summary>The Fourier transform of the ℤₙ × ℤ_T model: X(k, m) (Theorem 3).</summary>
    public Complex[,] Fourier(PeriodicVectorSignal x)
    {
        RequireCyclic();
        return JointDft.Forward(x);
    }

    /// <summary>The frequency response H(k, m) of a balanced convolution (Theorem 3).</summary>
    public Complex[,] FrequencyResponse(ConvolutionOperator filter)
    {
        RequireCyclic();
        return filter.TransferSurface();
    }

    private void RequireCyclic()
    {
        if (!IsCyclicPeriodic)
            throw new InvalidOperationException("Closed-form Fourier transform is implemented for the ℤₙ × ℤ_T model.");
    }
}
