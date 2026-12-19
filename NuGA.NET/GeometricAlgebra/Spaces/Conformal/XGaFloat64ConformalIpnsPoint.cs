using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.Spaces.Conformal;

/// <summary>
/// Represents a conformal IPNS point.
/// </summary>
public class XGaFloat64ConformalIpnsPoint :
    XGaFloat64ConformalIpnsVector
{
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ConformalIpnsPoint operator *(XGaFloat64ConformalIpnsPoint mv, double s)
    {
        return new XGaFloat64ConformalIpnsPoint(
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
    public static XGaFloat64ConformalIpnsPoint operator *(double s, XGaFloat64ConformalIpnsPoint mv)
    {
        return new XGaFloat64ConformalIpnsPoint(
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
    public static XGaFloat64ConformalIpnsPoint operator /(XGaFloat64ConformalIpnsPoint mv, double s)
    {
        return new XGaFloat64ConformalIpnsPoint(
            mv.Space,
            mv.Vector.Divide(s)
        );
    }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalIpnsPoint</c> type.
    /// </summary>
    /// <param name="space">The geometric space.</param>
    /// <param name="vector">The vector.</param>
    internal XGaFloat64ConformalIpnsPoint(XGaFloat64ConformalSpace space, XGaFloat64Vector vector)
        : base(space, vector)
    {
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalIpnsPoint</c> type.
    /// </summary>
    /// <param name="space">The geometric space.</param>
    /// <param name="vector">The vector.</param>
    /// <param name="assumeUnitWeight">The assume unit weight.</param>
    internal XGaFloat64ConformalIpnsPoint(XGaFloat64ConformalSpace space, XGaFloat64Vector vector, bool assumeUnitWeight)
        : base(space, vector, assumeUnitWeight)
    {
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        // TODO: Add one more condition to ensure this is a round point
        return Vector.IsValid() && 
               Vector.VSpaceDimensions <= Space.VSpaceDimensions;
    }

    /// <summary>
    /// Gets the position.
    /// </summary>
    /// <returns>The position.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetPosition()
    {
        // P = w (x + x^2/2 inf + o): the Euclidean part is stored at basis vectors 2, 3, ...
        return GetEuclideanPart().Divide(Weight());
    }
        
    /// <summary>
    /// Gets the normalized point.
    /// </summary>
    /// <returns>The normalized point.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64ConformalIpnsPoint GetNormalizedPoint()
    {
        if (AssumeUnitWeight)
            return this;
            
        return new XGaFloat64ConformalIpnsPoint(
            Space, 
            Vector.Divide(Weight()), 
            true
        );
    }
}