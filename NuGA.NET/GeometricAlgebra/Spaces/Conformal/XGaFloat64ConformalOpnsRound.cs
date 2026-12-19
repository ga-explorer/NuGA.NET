using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Spaces.Conformal;

/// <summary>
/// Represents a conformal OPNS round.
/// </summary>
public class XGaFloat64ConformalOpnsRound
    : XGaFloat64ConformalBlade
{
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ConformalOpnsRound operator *(XGaFloat64ConformalOpnsRound mv, double s)
    {
        return new XGaFloat64ConformalOpnsRound(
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
    public static XGaFloat64ConformalOpnsRound operator *(double s, XGaFloat64ConformalOpnsRound mv)
    {
        return new XGaFloat64ConformalOpnsRound(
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
    public static XGaFloat64ConformalOpnsRound operator /(XGaFloat64ConformalOpnsRound mv, double s)
    {
        return new XGaFloat64ConformalOpnsRound(
            mv.Space,
            mv.Blade.Divide(s)
        );
    }

        
    /// <inheritdoc />
    public override XGaFloat64KVector Blade { get; }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalOpnsRound</c> type.
    /// </summary>
    /// <param name="space">The geometric space.</param>
    /// <param name="blade">The blade.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64ConformalOpnsRound(XGaFloat64ConformalSpace space, XGaFloat64KVector blade)
        : base(space)
    {
        Blade = blade;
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
    /// Converts this object to an IPNS round.
    /// </summary>
    /// <returns>The IPNS round.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64ConformalIpnsRound ToIpnsRound()
    {
        return new XGaFloat64ConformalIpnsRound(
            Space,
            Blade.Dual(Space.VSpaceDimensions)
        );
    }
}