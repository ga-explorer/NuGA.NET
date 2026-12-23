using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// This class 
/// </summary>
public sealed class XGaFloat64EuclideanScalingRotor2D
    : XGaFloat64ScalingRotorBase
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="scalar0">The 0th scalar.</param>
    /// <returns>The resulting Euclidean scaling rotor 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64EuclideanScalingRotor2D Create(XGaFloat64Processor metric, double scalar0)
    {
        return new XGaFloat64EuclideanScalingRotor2D(metric, scalar0, 0d);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="scalar0">The 0th scalar.</param>
    /// <param name="scalar12">The scalar 12.</param>
    /// <returns>The resulting Euclidean scaling rotor 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64EuclideanScalingRotor2D Create(XGaFloat64Processor metric, double scalar0, double scalar12)
    {
        return new XGaFloat64EuclideanScalingRotor2D(metric, scalar0, scalar12);
    }


    /// <summary>
    /// Converts the operand to <c>XGaFloat64Multivector</c> (implicit conversion).
    /// </summary>
    /// <param name="rotor">The rotor.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator XGaFloat64Multivector(XGaFloat64EuclideanScalingRotor2D rotor)
    {
        return rotor.GetMultivector();
    }


    /// <summary>
    /// Gets the scalar part.
    /// </summary>
    public double Scalar0 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    public double Scalar12 { get; }


    private XGaFloat64EuclideanScalingRotor2D(XGaFloat64Processor metric, double scalar0, double scalar12)
        : base(metric)
    {
        Scalar0 = scalar0;
        Scalar12 = scalar12;
    }


    /// <inheritdoc />
    public override bool IsValid()
    {
        return true;
    }

    /// <summary>
    /// Gets the pure scaling rotor 2D inverse.
    /// </summary>
    /// <returns>The pure scaling rotor 2D inverse.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64EuclideanScalingRotor2D GetPureScalingRotor2DInverse()
    {
        var scalingFactor = GetScalingFactor();

        return new XGaFloat64EuclideanScalingRotor2D(
            Processor,
            Scalar0 / scalingFactor,
            -Scalar12 / scalingFactor
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetScalingFactor()
    {
        return Scalar0 * Scalar0 + Scalar12 * Scalar12;
    }

    /// <summary>
    /// Gets the pure rotor.
    /// </summary>
    /// <returns>The pure rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64EuclideanScalingRotor2D GetPureRotor()
    {
        var scalingFactor = 
            GetScalingFactor().Sqrt();

        return Create(
            Processor,
            Scalar0 / scalingFactor,
            Scalar12 / scalingFactor
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64ScalingRotor GetScalingRotorInverse()
    {
        return GetPureScalingRotor2DInverse();
    }

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="u1">The first u.</param>
    /// <param name="u2">The second u.</param>
    /// <returns>The resulting vector.</returns>
    public XGaFloat64Vector OmMap(double u1, double u2)
    {
        var s0 = (Scalar0 - Scalar12) * (Scalar0 + Scalar12);
        var s12 = 2 * Scalar0 * Scalar12;
        var v1 = s0 * u1 + s12 * u2;
        var v2 = s0 * u2 - s12 * u1;

        return Processor.Vector(v1, v2);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector mv)
    {
        return OmMap(mv[0], mv[1]);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector mv)
    {
        return GetScalingFactor() * mv;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector mv)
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

        var s0 = (Scalar0 - Scalar12) * (Scalar0 + Scalar12);
        var s12 = 2 * Scalar0 * Scalar12;

        var scalingFactor = GetScalingFactor();

        var v0 = scalingFactor * mv0;
        var v1 = s0 * mv1 + s12 * mv2;
        var v2 = s0 * mv2 - s12 * mv1;
        var v12 = scalingFactor * mv12;

        return Processor
            .CreateMultivectorComposer()
            .SetScalarTerm(v0)
            .SetVectorTerm(0, v1)
            .SetVectorTerm(1, v2)
            .SetBivectorTerm(0, 1, v12)
            .GetMultivector();
    }


    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public EuclideanScalingRotor2D GpSquared()
    //{
    //    var s0 = ScalarProcessor.Subtract(
    //        ScalarProcessor.Times(Scalar0, Scalar0),
    //        ScalarProcessor.Times(Scalar12, Scalar12)
    //    );

    //    var s12 = ScalarProcessor.Times(
    //        ScalarProcessor.ScalarTwo,
    //        ScalarProcessor.Times(Scalar0, Scalar12)
    //    );

    //    return new EuclideanScalingRotor2D(GeometricProcessor, s0, s12);
    //}
        
    /// <summary>
    /// Computes the geometric product of this element with <paramref name="rotor2"/> (this is the left operand).
    /// </summary>
    /// <param name="rotor2">The second rotor.</param>
    /// <returns>The geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64EuclideanScalingRotor2D Gp(XGaFloat64EuclideanScalingRotor2D rotor2)
    {
        var s0 = Scalar0 * rotor2.Scalar0 - Scalar12 * rotor2.Scalar12;
        var s12 = Scalar0 * rotor2.Scalar12 + Scalar12 * rotor2.Scalar0;

        return new XGaFloat64EuclideanScalingRotor2D(Processor, s0, s12);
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

    //    return GeometricProcessor.CreateVectorStorage(v1, v2);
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
        var scalingFactor = GetScalingFactor();

        return Processor
            .CreateMultivectorComposer()
            .SetScalarTerm(Scalar0 / scalingFactor)
            .SetBivectorTerm(0, 1, -Scalar12 / scalingFactor)
            .GetMultivector();
    }
}