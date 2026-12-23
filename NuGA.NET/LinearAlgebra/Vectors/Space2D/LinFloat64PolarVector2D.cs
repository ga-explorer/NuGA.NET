using System.Runtime.CompilerServices;
using System.Text;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Represents a polar vector 2-D.
/// </summary>
public sealed class LinFloat64PolarVector2D :
    ILinFloat64PolarVector2D
{
    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 2;

    /// <summary>
    /// Gets the polar angle.
    /// </summary>
    public LinFloat64PolarAngle PolarAngle { get; }

    /// <summary>
    /// Gets the r.
    /// </summary>
    public double R { get; }

    /// <summary>
    /// Gets the x component.
    /// </summary>
    public double X
        => R * PolarAngle.CosValue;

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public double Y
        => R * PolarAngle.SinValue;

    /// <summary>
    /// Gets the first item.
    /// </summary>
    public double Item1
        => X;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public double Item2
        => Y;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="i">The i.</param>
    public double this[int i] 
        => i switch
        {
            0 => X,
            1 => Y,
            _ => Float64Scalar.Zero
        };
    

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64PolarVector2D"/> type.
    /// </summary>
    /// <param name="r">The r.</param>
    /// <param name="theta">The theta.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarVector2D(double r, LinFloat64PolarAngle theta)
    {
        if (!r.IsValid())
            throw new ArgumentException(nameof(r));

        if (r > 0)
        {
            R = r;
            PolarAngle = theta;
        }
        else if (r < 0)
        {
            R = -r;
            PolarAngle = theta.OppositeAngle();
        }
        else
        {
            R = 0;
            PolarAngle = LinFloat64PolarAngle.Angle0;
        }
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64PolarVector2D"/> type.
    /// </summary>
    /// <param name="theta">The theta.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarVector2D(LinFloat64PolarAngle theta)
    {
        R = 1;
        PolarAngle = theta;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return R.IsValid() &&
               R >= 0 &&
               PolarAngle.IsValid();
    }

    /// <summary>
    /// Determines whether this object is a unit vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsUnitVector()
    {
        return R.IsOne();
    }

    /// <summary>
    /// Determines whether this object is nearly unit vector, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearUnitVector(double tolerance = Float64Utils.DefaultTolerance)
    {
        return R.IsNearOne(tolerance);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return new StringBuilder()
            .Append("Polar Position< r: ")
            .Append(R.ToString("G"))
            .Append(", theta: ")
            .Append(PolarAngle)
            .Append(" >")
            .ToString();
    }
}