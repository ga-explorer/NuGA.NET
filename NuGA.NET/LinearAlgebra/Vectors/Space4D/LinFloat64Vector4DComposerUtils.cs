using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Tuples;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;

/// <summary>
/// Extension and helper methods for vector 4-D composer values.
/// </summary>
public static class LinFloat64Vector4DComposerUtils
{
    
    /// <summary>
    /// Converts the given value to a linear vector 4-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D ToLinVector4D(this IQuad<double> vector)
    {
        return vector is LinFloat64Vector4D vector4D
            ? vector4D
            : LinFloat64Vector4D.Create(vector.Item1, vector.Item2, vector.Item3, vector.Item4);
    }
    
    /// <summary>
    /// Converts the given value to a linear vector 4-D.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D ToLinVector4D(this IPair<double> tuple)
    {
        return LinFloat64Vector4D.Create(
            tuple.Item1,
            tuple.Item2,
            Float64Scalar.Zero,
            Float64Scalar.Zero
        );
    }

    /// <summary>
    /// Converts the given value to a linear vector 4-D.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D ToLinVector4D(this IntTuple2D tuple)
    {
        return LinFloat64Vector4D.Create(tuple.Item1, tuple.Item2, 0.0d, 0.0d);
    }

    /// <summary>
    /// Converts the given value to a linear vector 4-D.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D ToLinVector4D(this ITriplet<double> tuple)
    {
        return LinFloat64Vector4D.Create(
            tuple.Item1,
            tuple.Item2,
            tuple.Item3,
            Float64Scalar.Zero
        );
    }

    /// <summary>
    /// Converts the given value to a linear vector 4-D.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D ToLinVector4D(this IntTuple3D tuple)
    {
        return LinFloat64Vector4D.Create(tuple.ItemX, tuple.ItemY, tuple.ItemZ, 0.0d);
    }
    
    /// <summary>
    /// Converts the given value to a linear vector 4-D.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector4D ToLinVector4D(this IEnumerable<double> scalarList)
    {
        var scalarArray = new double[4];

        var i = 0;
        foreach (var scalar in scalarList)
            scalarArray[i++] = scalar;

        return LinFloat64Vector4D.Create(
            scalarArray[0],
            scalarArray[1],
            scalarArray[2],
            scalarArray[3]
        );
    }


    /// <summary>
    /// Converts the given value to a linear vector 4-D sequence.
    /// </summary>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<LinFloat64Vector4D> ToLinVector4DSequence(this IEnumerable<IQuad<double>> vectorList)
    {
        return vectorList.Select(v => v.ToLinVector4D());
    }
    
    /// <summary>
    /// Converts the given value to a linear vector 4-D list.
    /// </summary>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyList<LinFloat64Vector4D> ToLinVector4DList(this IReadOnlyList<IQuad<double>> vectorList)
    {
        return vectorList.Select(v => v.ToLinVector4D()).ToArray();
    }
    
    /// <summary>
    /// Converts the given value to a linear vector 4-D list.
    /// </summary>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D[] ToLinVector4DList(this IQuad<double>[] vectorList)
    {
        return vectorList.Select(v => v.ToLinVector4D()).ToArray();
    }

    
    /// <summary>
    /// Computes the real part to linear vector 4-D.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D RealPartToLinVector4D(this IQuad<Complex> tuple)
    {
        return LinFloat64Vector4D.Create(
            tuple.Item1.Real,
            tuple.Item2.Real,
            tuple.Item3.Real,
            tuple.Item4.Real
        );
    }

    /// <summary>
    /// Computes the imaginary part to linear vector 4-D.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D ImaginaryPartToLinVector4D(this IQuad<Complex> tuple)
    {
        return LinFloat64Vector4D.Create(
            tuple.Item1.Imaginary,
            tuple.Item2.Imaginary,
            tuple.Item3.Imaginary,
            tuple.Item4.Imaginary
        );
    }


}