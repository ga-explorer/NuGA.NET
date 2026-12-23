using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// Represents an Euclidean scaling rotor squared 2D.
/// </summary>
public sealed class XGaFloat64EuclideanScalingRotorSquared2D
    : XGaFloat64ScalingRotorBase
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="scalar0">The 0th scalar.</param>
    /// <returns>The resulting Euclidean scaling rotor squared 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64EuclideanScalingRotorSquared2D Create(XGaFloat64Processor processor, double scalar0)
    {
        return new XGaFloat64EuclideanScalingRotorSquared2D(processor, scalar0, 0d);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="scalar0">The 0th scalar.</param>
    /// <param name="scalar12">The scalar 12.</param>
    /// <returns>The resulting Euclidean scaling rotor squared 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64EuclideanScalingRotorSquared2D Create(XGaFloat64Processor processor, double scalar0, double scalar12)
    {
        return new XGaFloat64EuclideanScalingRotorSquared2D(processor, scalar0, scalar12);
    }


    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static implicit operator Multivector(PureScalingRotor rotor)
    //{
    //    return rotor.Multivector;
    //}


    /// <summary>
    /// Gets the scalar part.
    /// </summary>
    public double Scalar0 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    public double Scalar12 { get; }


    private XGaFloat64EuclideanScalingRotorSquared2D(XGaFloat64Processor processor, double scalar0, double scalar12)
        : base(processor)
    {
        Scalar0 = scalar0;
        Scalar12 = scalar12;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return true;
    }

    /// <summary>
    /// Gets the pure scaling rotor squared 2D inverse.
    /// </summary>
    /// <returns>The pure scaling rotor squared 2D inverse.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64EuclideanScalingRotorSquared2D GetPureScalingRotorSquared2DInverse()
    {
        var scalingFactorSquared = GetScalingFactorSquared();

        return new XGaFloat64EuclideanScalingRotorSquared2D(
            Processor,
            Scalar0 / scalingFactorSquared,
            -Scalar12 / scalingFactorSquared
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetScalingFactor()
    {
        return Scalar0.Hypot(Scalar12);
    }
        
    /// <summary>
    /// Gets the scaling factor squared.
    /// </summary>
    /// <returns>The scaling factor squared.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetScalingFactorSquared()
    {
        return Scalar0 * Scalar0 + Scalar12 * Scalar12;
    }

    /// <summary>
    /// Gets the pure rotor squared 2D.
    /// </summary>
    /// <returns>The pure rotor squared 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64EuclideanScalingRotorSquared2D GetPureRotorSquared2D()
    {
        var scalingFactor = 
            GetScalingFactor();

        return Create(
            Processor,
            Scalar0 / scalingFactor,
            Scalar12 / scalingFactor
        );
    }

    /// <inheritdoc />
    public override IXGaFloat64Outermorphism GetOmAdjoint()
    {
        return new XGaFloat64EuclideanScalingRotorSquared2D(Processor, Scalar0, -Scalar12);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64ScalingRotor GetScalingRotorInverse()
    {
        return GetPureScalingRotorSquared2DInverse();
    }

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="u1">The first u.</param>
    /// <param name="u2">The second u.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector OmMap(double u1, double u2)
    {
        var v1 = Scalar0 * u1 + Scalar12 * u2;
        var v2 = Scalar0 * u2 - Scalar12 * u1;

        return Processor.Vector(v1, v2);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector mv)
    {
        var u1 = mv[0];
        var u2 = mv[1];

        return OmMap(u1, u2);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector mv)
    {
        return GetScalingFactor() * mv;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector)
    {
        throw new InvalidOperationException();
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector mv)
    {
        var mv0 = mv.Scalar();
        var mv1 = mv[0];
        var mv2 = mv[1];
        var mv12 = mv[0, 1];
            
        var scalingFactor = GetScalingFactor();

        var v0 = scalingFactor * mv0;
        var v1 = Scalar0 * mv1 + Scalar12 * mv2;
        var v2 = Scalar0 * mv2 - Scalar12 * mv1;
        var v12 = scalingFactor * mv12;

        return Processor.Multivector2D(v0, v1, v2, v12);
    }


    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public EuclideanScalingRotorSquared2D GpSquared()
    //{
    //    var s0 = ScalarProcessor.Subtract(
    //        ScalarProcessor.Times(Scalar0, Scalar0),
    //        ScalarProcessor.Times(Scalar12, Scalar12)
    //    );

    //    var s12 = ScalarProcessor.Times(
    //        ScalarProcessor.ScalarTwo,
    //        ScalarProcessor.Times(Scalar0, Scalar12)
    //    );

    //    return new EuclideanScalingRotorSquared2D(s0, s12);
    //}

    /// <summary>
    /// Computes the geometric product of this element with <paramref name="rotor2"/> (this is the left operand).
    /// </summary>
    /// <param name="rotor2">The second rotor.</param>
    /// <returns>The geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64EuclideanScalingRotorSquared2D Gp(XGaFloat64EuclideanScalingRotorSquared2D rotor2)
    {
        var s0 = Scalar0 * rotor2.Scalar0 - Scalar12 * rotor2.Scalar12;
        var s12 = Scalar0 * rotor2.Scalar12 + Scalar12 * rotor2.Scalar0;

        return new XGaFloat64EuclideanScalingRotorSquared2D(Processor, s0, s12);
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public VectorStorage Gp(VectorStorage vector)
    //{
    //    var u1 = ScalarProcessor.GetTermScalarByIndex(vector, 0);
    //    var u2 = ScalarProcessor.GetTermScalarByIndex(vector, 1);

    //    var v1 = ScalarProcessor.Add(
    //        ScalarProcessor.Times(Scalar0, u1),
    //        ScalarProcessor.Times(Scalar12, u2)
    //    );

    //    var v2 = ScalarProcessor.Subtract(
    //        ScalarProcessor.Times(Scalar0, u2),
    //        ScalarProcessor.Times(Scalar12, u1)
    //    );

    //    return ScalarProcessor.CreateVectorStorage(v1, v2);
    //}


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivector()
    {
        return Processor
            .CreateMultivectorComposer()
            .SetScalarTerm(Scalar0)
            .SetBivectorTerm(0, 1, Scalar12)
            .GetMultivector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorReverse()
    {
        return Processor
            .CreateMultivectorComposer()
            .SetScalarTerm(Scalar0)
            .SetBivectorTerm(0, 1, -Scalar12)
            .GetMultivector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorInverse()
    {
        return GetPureScalingRotorSquared2DInverse().GetMultivector();
    }
}