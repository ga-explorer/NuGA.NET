using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;

/// <summary>
/// A general linear map on R^n stored as a dense square MathNet matrix. Use it when the
/// matrix is dense; <see cref="LinFloat64UnilinearMap"/> is the sparse alternative.
/// The determinant is computed lazily, on first use.
/// </summary>
public sealed class LinFloat64MatrixLinearMap :
    LinFloat64UnilinearMapBase
{
    /// <summary>
    /// Creates a map from a square matrix. The matrix is copied, so later changes to
    /// <paramref name="mapArray"/> do not affect the map.
    /// </summary>
    /// <exception cref="ArgumentException">The matrix is not square.</exception>
    public static LinFloat64MatrixLinearMap Create(Matrix<double> mapArray)
    {
        if (mapArray.RowCount != mapArray.ColumnCount)
            throw new ArgumentException("The matrix must be square", nameof(mapArray));

        return new LinFloat64MatrixLinearMap(mapArray.Clone());
    }


    private readonly Matrix<double> _mapArray;

    private double? _determinant;

    /// <summary>
    /// The size n of the square matrix.
    /// </summary>
    public override int VSpaceDimensions
        => _mapArray.RowCount;

    /// <summary>
    /// The determinant of the matrix, computed on first use (an O(n^3) LU
    /// decomposition - do not touch it on hot paths that do not need it).
    /// </summary>
    public double Determinant
    {
        get
        {
            _determinant ??= _mapArray.Determinant();
            return _determinant.Value;
        }
    }

    /// <summary>
    /// True if the determinant is negative.
    /// </summary>
    public override bool SwapsHandedness
        => Determinant < 0;


    private LinFloat64MatrixLinearMap(Matrix<double> mapArray)
    {
        _mapArray = mapArray;
    }


    /// <summary>
    /// True if no entry of the matrix is NaN.
    /// </summary>
    public override bool IsValid()
    {
        return _mapArray.Enumerate().All(s => s.IsValid());
    }

    /// <summary>
    /// Column <paramref name="basisIndex"/> of the matrix (e_j itself for j &gt;= n).
    /// </summary>
    public override LinFloat64Vector MapBasisVector(int basisIndex)
    {
        return basisIndex < VSpaceDimensions
            ? _mapArray.Column(basisIndex).ToArray().ToLinVector()
            : basisIndex.ToLinVector();
    }

    /// <summary>
    /// The matrix-vector product; components with index &gt;= n are passed through unchanged.
    /// </summary>
    public override LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        var n = VSpaceDimensions;
        var composer = LinFloat64VectorComposer.Create();

        // Very sparse input vector: touch only the stored columns. For any
        // denser input this costs Count*n dictionary operations and is much
        // slower than the dense path below.
        if (vector.Count * 8 <= n)
        {
            foreach (var (j, scalar) in vector)
            {
                if (j >= n)
                {
                    composer.AddTerm(j, scalar);
                    continue;
                }

                for (var i = 0; i < n; i++)
                    composer.AddTerm(i, _mapArray[i, j] * scalar);
            }

            return composer.GetLinVector();
        }

        // Dense input vector: run the dense MathNet matrix-vector product
        // (contiguous arrays, no per-term dictionary operations) and add the
        // pass-through components separately
        var denseArray = new double[n];
        foreach (var (j, scalar) in vector)
        {
            if (j >= n)
                composer.AddTerm(j, scalar);
            else
                denseArray[j] = scalar;
        }

        var mappedArray = _mapArray
            .Multiply(Vector<double>.Build.Dense(denseArray))
            .ToArray();

        return composer
            .SetTerms(mappedArray)
            .GetLinVector();
    }

    /// <summary>
    /// A copy of the matrix as a 2D array.
    /// </summary>
    public double[,] ToArray2D()
    {
        return _mapArray.ToArray();
    }

    /// <summary>
    /// A copy of the matrix.
    /// </summary>
    public Matrix<double> ToMatrix()
    {
        return _mapArray.Clone();
    }

    /// <summary>
    /// The inverse map, computed with a dense LU decomposition.
    /// </summary>
    /// <exception cref="InvalidOperationException">The matrix is singular.</exception>
    public override ILinFloat64UnilinearMap GetInverseMap()
    {
        if (Determinant == 0d)
            throw new InvalidOperationException("The linear map is singular");

        return new LinFloat64MatrixLinearMap(
            _mapArray.Inverse()
        );
    }

    /// <summary>
    /// True if the matrix is orthogonal within the tolerance.
    /// </summary>
    public override bool IsNearReflection(double tolerance = Float64Utils.DefaultTolerance)
    {
        return _mapArray.IsSquareOrthogonal(tolerance);
    }

    /// <summary>
    /// True if the matrix is the identity within the tolerance.
    /// </summary>
    public override bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        return _mapArray.IsNearIdentity(tolerance);
    }
}
