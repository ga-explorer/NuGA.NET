using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Spaces.Conformal;

/// <summary>
/// Represents a conformal OPNS hyper plane.
/// </summary>
public class XGaFloat64ConformalOpnsHyperPlane :
    XGaFloat64ConformalBlade
{
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ConformalOpnsHyperPlane operator *(XGaFloat64ConformalOpnsHyperPlane mv, double s)
    {
        return new XGaFloat64ConformalOpnsHyperPlane(
            mv.Space,
            mv.Blade.Times(s)
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="mv">The multivector operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ConformalOpnsHyperPlane operator *(double s, XGaFloat64ConformalOpnsHyperPlane mv)
    {
        return new XGaFloat64ConformalOpnsHyperPlane(
            mv.Space,
            mv.Blade.Times(s)
        );
    }


    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ConformalOpnsHyperPlane operator /(XGaFloat64ConformalOpnsHyperPlane mv, double s)
    {
        return new XGaFloat64ConformalOpnsHyperPlane(
            mv.Space,
            mv.Blade.Divide(s)
        );
    }
        
        
    /// <inheritdoc />
    public override XGaFloat64KVector Blade { get; }
        

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalOpnsHyperPlane</c> type.
    /// </summary>
    /// <param name="space">The geometric space.</param>
    /// <param name="vector">The vector.</param>
    internal XGaFloat64ConformalOpnsHyperPlane(XGaFloat64ConformalSpace space, XGaFloat64KVector vector)
        : base(space)
    {
        Blade = vector;
    }

        
    /// <inheritdoc />
    public override bool IsValid()
    {
        throw new NotImplementedException();
    }
        
    /// <summary>
    /// Computes the square of the given operand.
    /// </summary>
    /// <returns>The resulting scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Square()
    {
        return Blade.SpSquared();
    }

    /// <summary>
    /// Converts this object to an IPNS hyper plane.
    /// </summary>
    /// <returns>The IPNS hyper plane.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64ConformalIpnsHyperPlane ToIpnsHyperPlane()
    {
        return new XGaFloat64ConformalIpnsHyperPlane(
            Space,
            Blade.Dual(Space.VSpaceDimensions).GetVectorPart()
        );
    }
}