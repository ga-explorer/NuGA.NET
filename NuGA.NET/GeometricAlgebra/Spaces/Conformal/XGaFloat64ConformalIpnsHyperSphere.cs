using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Spaces.Conformal;

/// <summary>
/// Represents a conformal IPNS hyper sphere.
/// </summary>
public class XGaFloat64ConformalIpnsHyperSphere :
    XGaFloat64ConformalIpnsVector
{
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ConformalIpnsHyperSphere operator *(XGaFloat64ConformalIpnsHyperSphere mv, double s)
    {
        return new XGaFloat64ConformalIpnsHyperSphere(
            mv.Space,
            mv.Vector.Times(s)
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="mv">The multivector operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ConformalIpnsHyperSphere operator *(double s, XGaFloat64ConformalIpnsHyperSphere mv)
    {
        return new XGaFloat64ConformalIpnsHyperSphere(
            mv.Space,
            mv.Vector.Times(s)
        );
    }


    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ConformalIpnsHyperSphere operator /(XGaFloat64ConformalIpnsHyperSphere mv, double s)
    {
        return new XGaFloat64ConformalIpnsHyperSphere(
            mv.Space,
            mv.Vector.Divide(s)
        );
    }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalIpnsHyperSphere</c> type.
    /// </summary>
    /// <param name="space">The geometric space.</param>
    /// <param name="vector">The vector.</param>
    internal XGaFloat64ConformalIpnsHyperSphere(XGaFloat64ConformalSpace space, XGaFloat64Vector vector)
        : base(space, vector)
    {
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalIpnsHyperSphere</c> type.
    /// </summary>
    /// <param name="space">The geometric space.</param>
    /// <param name="vector">The vector.</param>
    /// <param name="assumeUnitWeight">The assume unit weight.</param>
    internal XGaFloat64ConformalIpnsHyperSphere(XGaFloat64ConformalSpace space, XGaFloat64Vector vector, bool assumeUnitWeight)
        : base(space, vector, assumeUnitWeight)
    {
    }
        
        
    /// <inheritdoc />
    public override bool IsValid()
    {
        throw new NotImplementedException();
    }

    /// <summary>
    /// Gets the center.
    /// </summary>
    /// <returns>The center.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetCenter()
    {
        // S = w (c + (c^2 - r^2)/2 inf + o)
        return GetEuclideanPart().Divide(Weight());
    }

    /// <summary>
    /// Gets the radius squared.
    /// </summary>
    /// <returns>The radius squared.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetRadiusSquared()
    {
        // S . S = w^2 r^2 (negative for imaginary spheres). The squares of the coordinates on basis
        // vectors 0 and 1 grow like |c|^4 and nearly cancel, so their difference is factored:
        // S1^2 - S0^2 = -(S0 - S1)(S0 + S1) with S0 - S1 = w.
        var weight = Weight();
        var euclideanPart = GetEuclideanPart();

        return (euclideanPart.ESpSquared() / weight - (Vector[0] + Vector[1])) / weight;
    }

    /// <summary>
    /// Gets the radius.
    /// </summary>
    /// <returns>The radius.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetRadius()
    {
        return GetRadiusSquared().SqrtOfAbs();
    }
        
    /// <summary>
    /// Converts this object to an OPNS hyper sphere.
    /// </summary>
    /// <returns>The OPNS hyper sphere.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64ConformalOpnsHyperSphere ToOpnsHyperSphere()
    {
        return new XGaFloat64ConformalOpnsHyperSphere(
            Space,
            Vector.UnDual(Space.VSpaceDimensions)
        );
    }
        
    /// <summary>
    /// Gets the normalized sphere.
    /// </summary>
    /// <returns>The normalized sphere.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64ConformalIpnsHyperSphere GetNormalizedSphere()
    {
        if (AssumeUnitWeight)
            return this;

        var vector = Vector.Divide(Weight());

        return new XGaFloat64ConformalIpnsHyperSphere(
            Space, 
            vector, 
            true
        );
    }
}