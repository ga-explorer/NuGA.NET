using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Tuples;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space2D;

/// <summary>
/// Extension and helper methods for vector 2-D composer values.
/// </summary>
public static class LinFloat64Vector2DComposerUtils
{
    /// <summary>
    /// Converts the given value to a mutable tuple 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorComposer2D ToMutableTuple2D(this IPair<double> vector)
    {
        return new LinFloat64VectorComposer2D(vector.Item1, vector.Item2);
    }

    /// <summary>
    /// Computes the xy to linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D XyToLinVector2D(this ITriplet<double> vector)
    {
        return LinFloat64Vector2D.Create(vector.Item1, vector.Item2);
    }

    /// <summary>
    /// Computes the yx to linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D YxToLinVector2D(this ITriplet<double> vector)
    {
        return LinFloat64Vector2D.Create(vector.Item2, vector.Item1);
    }

    /// <summary>
    /// Computes the xz to linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D XzToLinVector2D(this ITriplet<double> vector)
    {
        return LinFloat64Vector2D.Create(vector.Item1, vector.Item3);
    }

    /// <summary>
    /// Computes the zx to linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ZxToLinVector2D(this ITriplet<double> vector)
    {
        return LinFloat64Vector2D.Create(vector.Item3, vector.Item1);
    }

    /// <summary>
    /// Computes the yz to linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D YzToLinVector2D(this ITriplet<double> vector)
    {
        return LinFloat64Vector2D.Create(vector.Item2, vector.Item3);
    }

    /// <summary>
    /// Computes the zy to linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ZyToLinVector2D(this ITriplet<double> vector)
    {
        return LinFloat64Vector2D.Create(vector.Item3, vector.Item2);
    }

    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToLinVector2D(this IntTuple3D vector)
    {
        return LinFloat64Vector2D.Create(
            vector.ItemX,
            vector.ItemY
        );
    }

    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToLinVector2D(this IQuad<double> vector)
    {
        return LinFloat64Vector2D.Create(vector.Item1, vector.Item2);
    }


    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToLinVector2D(this IPair<int> vector)
    {
        return LinFloat64Vector2D.Create(
            vector.Item1,
            vector.Item2
        );
    }

    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToLinVector2D(this IPair<long> vector)
    {
        return LinFloat64Vector2D.Create(
            vector.Item1,
            vector.Item2
        );
    }

    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToLinVector2D(this IPair<float> vector)
    {
        return LinFloat64Vector2D.Create(
            vector.Item1,
            vector.Item2
        );
    }

    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToLinVector2D(this IPair<double> vector)
    {
        return vector is LinFloat64Vector2D v 
            ? v 
            : LinFloat64Vector2D.Create(
               vector.Item1,
               vector.Item2
            );
    }

    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <typeparam name="T">The scalar type.</typeparam>
    /// <param name="vector">The vector.</param>
    /// <param name="scalarMapping">The scalar mapping.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToLinVector2D<T>(this IPair<T> vector, Func<T, double> scalarMapping)
    {
        return LinFloat64Vector2D.Create(
            scalarMapping(vector.Item1),
            scalarMapping(vector.Item2)
        );
    }
    

    /// <summary>
    /// Converts the given value to a linear vector 2-D sequence.
    /// </summary>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<LinFloat64Vector2D> ToLinVector2DSequence(this IEnumerable<IPair<double>> vectorList)
    {
        return vectorList.Select(v => v.ToLinVector2D());
    }
    
    /// <summary>
    /// Converts the given value to a linear vector 2-D list.
    /// </summary>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyList<LinFloat64Vector2D> ToLinVector2DList(this IReadOnlyList<IPair<double>> vectorList)
    {
        return vectorList.Select(v => v.ToLinVector2D()).ToArray();
    }
    
    /// <summary>
    /// Converts the given value to a linear vector 2-D list.
    /// </summary>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D[] ToLinVector2DList(this IPair<double>[] vectorList)
    {
        return vectorList.Select(v => v.ToLinVector2D()).ToArray();
    }


    /// <summary>
    /// Computes the real part to linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D RealPartToLinVector2D(this IPair<Complex> vector)
    {
        return LinFloat64Vector2D.Create(
            vector.Item1.Real,
            vector.Item2.Real
        );
    }

    /// <summary>
    /// Computes the imaginary part to linear vector 2-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ImaginaryPartToLinVector2D(this IPair<Complex> vector)
    {
        return LinFloat64Vector2D.Create(
            vector.Item1.Imaginary,
            vector.Item2.Imaginary
        );
    }

    /// <summary>
    /// Returns a unit vector from the given one. If the length of the given vector is near zero
    /// it's returned as-is
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="zeroAsSymmetric">The zero as symmetric.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToUnitLinVector2D(this IPair<double> vector, bool zeroAsSymmetric = true)
    {
        var s = vector.L2Norm();

        if (s.IsZero())
            return zeroAsSymmetric
                ? LinFloat64Vector2D.UnitSymmetric
                : LinFloat64Vector2D.Zero;

        s = 1.0d / s;
        return LinFloat64Vector2D.Create(vector.Item1 * s, vector.Item2 * s);
    }

    /// <summary>
    /// Converts this object to a unit linear vector 2-D.
    /// </summary>
    /// <param name="vectorX">The vector x.</param>
    /// <param name="vectorY">The vector y.</param>
    /// <param name="zeroAsSymmetric">The zero as symmetric.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToUnitLinVector2D(double vectorX, double vectorY, bool zeroAsSymmetric = true)
    {
        var s = LinFloat64Vector2DUtils.L2Norm(vectorX, vectorY);

        if (s.IsZero())
            return zeroAsSymmetric
                ? LinFloat64Vector2D.UnitSymmetric
                : LinFloat64Vector2D.Zero;

        s = 1.0d / s;
        return LinFloat64Vector2D.Create(vectorX * s, vectorY * s);
    }

    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <param name="complexNumber">The complex number.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToLinVector2D(this Complex complexNumber)
    {
        return LinFloat64Vector2D.Create(
            complexNumber.Real,
            complexNumber.Imaginary
        );
    }

    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <param name="polarPosition">The polar position.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToLinVector2D(this ILinFloat64PolarVector2D polarPosition)
    {
        return LinFloat64Vector2D.Create(
            polarPosition.R * polarPosition.PolarAngle.CosValue,
            polarPosition.R * polarPosition.PolarAngle.SinValue
        );
    }
    
    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <param name="polarPosition">The polar position.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ToLinVector2D(this ILinFloat64PolarVector2D polarPosition, Float64Scalar scalingFactor)
    {
        return LinFloat64Vector2D.Create(
            scalingFactor * polarPosition.R * polarPosition.PolarAngle.CosValue,
            scalingFactor * polarPosition.R * polarPosition.PolarAngle.SinValue
        );
    }

    /// <summary>
    /// Converts the given value to a linear polar vector 2-D.
    /// </summary>
    /// <param name="complexNumber">The complex number.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarVector2D ToLinPolarVector2D(this Complex complexNumber)
    {
        return new LinFloat64PolarVector2D(
            complexNumber.Magnitude,
            complexNumber.GetPhaseAsPolarAngle()
        );
    }

    /// <summary>
    /// Converts the given value to a linear polar vector 2-D.
    /// </summary>
    /// <param name="point">The point.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarVector2D ToLinPolarVector2D(this IPair<double> point)
    {
        return new LinFloat64PolarVector2D(
            point.L2Norm(),
            LinFloat64PolarAngle.FromVector(point)
        );
    }

    /// <summary>
    /// Converts the given value to a linear vector 2-D.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector2D ToLinVector2D(this IEnumerable<double> scalarList)
    {
        var scalarArray = new double[2];

        var i = 0;
        foreach (var scalar in scalarList)
            scalarArray[i++] = scalar;

        return LinFloat64Vector2D.Create(
            scalarArray[0],
            scalarArray[1]
        );
    }

}