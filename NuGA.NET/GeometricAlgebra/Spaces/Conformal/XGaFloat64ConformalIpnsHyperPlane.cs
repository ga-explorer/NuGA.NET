using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.Spaces.Conformal;

/// <summary>
/// Represents a conformal IPNS hyper plane.
/// </summary>
public class XGaFloat64ConformalIpnsHyperPlane :
    XGaFloat64ConformalIpnsVector
{
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ConformalIpnsHyperPlane operator *(XGaFloat64ConformalIpnsHyperPlane mv, double s)
    {
        return new XGaFloat64ConformalIpnsHyperPlane(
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
    public static XGaFloat64ConformalIpnsHyperPlane operator *(double s, XGaFloat64ConformalIpnsHyperPlane mv)
    {
        return new XGaFloat64ConformalIpnsHyperPlane(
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
    public static XGaFloat64ConformalIpnsHyperPlane operator /(XGaFloat64ConformalIpnsHyperPlane mv, double s)
    {
        return new XGaFloat64ConformalIpnsHyperPlane(
            mv.Space,
            mv.Vector.Divide(s)
        );
    }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalIpnsHyperPlane</c> type.
    /// </summary>
    /// <param name="space">The geometric space.</param>
    /// <param name="vector">The vector.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64ConformalIpnsHyperPlane(XGaFloat64ConformalSpace space, XGaFloat64Vector vector)
        : base(space, vector)
    {
    }

        
        
    /// <inheritdoc />
    public override bool IsValid()
    {
        throw new NotImplementedException();
    }

    /// <summary>
    /// Gets the normal.
    /// </summary>
    /// <returns>The normal.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetNormal()
    {
        // Pi = n + delta inf: the normal is stored at basis vectors 2, 3, ...
        return GetEuclideanPart();
    }
        
    /// <summary>
    /// Converts this object to an OPNS hyper plane.
    /// </summary>
    /// <returns>The OPNS hyper plane.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64ConformalOpnsHyperPlane ToOpnsHyperPlane()
    {
        return new XGaFloat64ConformalOpnsHyperPlane(
            Space,
            Vector.UnDual(Space.VSpaceDimensions)
        );
    }
}