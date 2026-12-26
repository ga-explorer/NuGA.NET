using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A linear measurement as vectors and a blade of a Euclidean space.</summary>
/// <remarks>
/// Each random number of the problem with variance 1 is an axis of <see cref="Space"/>: first those of the state, then those of
/// the noise. A random variable with mean 0 is a vector, and the covariance of two variables is their inner product. The
/// measured variables span <see cref="MeasurementBlade"/>. The best estimate of the state is the projection on this blade, the
/// error of the estimate is the rejection, and the weight of the blade is the root of the determinant of the innovation
/// covariance. This view is for teaching and for checks. <see cref="LinearKalmanFilter"/> gives the same numbers.
/// </remarks>
public sealed class UpdateGeometry
{
    private readonly RealVector _mean;

    internal UpdateGeometry(RealVector mean, Covariance covariance, RealVector measured, RealMatrix matrix, Covariance noise)
    {
        if (!covariance.IsFinite) throw new ArgumentException("A state with unknown directions has no finite vectors.");

        _mean = mean;
        var (p, r) = (covariance.Root, noise.Root);
        Space = EuclideanQuadraticSpace.Euclidean(p.ColumnCount + r.ColumnCount);
        StateVectors = Beside(p, new DenseMatrix(mean.Count, r.ColumnCount));
        MeasurementVectors = Beside(Times(matrix, p), r);
        Innovation = measured - matrix * mean;
        MeasurementBlade = Space.Subspace(MeasurementVectors.Transpose());
        if (MeasurementBlade.IsZero())
            throw new ArgumentException("The measurements depend on each other, so their outer product is zero.");
    }

    /// <summary>The Euclidean space of the random numbers.</summary>
    public EuclideanQuadraticSpace Space { get; }

    /// <summary>One row for each coordinate of the state.</summary>
    public RealMatrix StateVectors { get; }

    /// <summary>One row for each measured number.</summary>
    public RealMatrix MeasurementVectors { get; }

    /// <summary>The measured values minus their prediction.</summary>
    public RealVector Innovation { get; }

    /// <summary>The outer product of the measurement vectors.</summary>
    public EuclideanSubspace MeasurementBlade { get; }

    /// <summary>
    /// The vector y of the measurement blade whose inner products with the measurement vectors are the innovations. It has the
    /// most probable values of all random numbers, and |y|² is the normalised innovation squared.
    /// </summary>
    public RealVector DataVector
    {
        get
        {
            var q = MeasurementBlade.BasisMatrix;

            return q * (MeasurementVectors * q).Solve(Innovation);
        }
    }

    /// <summary>The updated mean.</summary>
    public RealVector Estimate => _mean + StateVectors * DataVector;

    /// <summary>The rejections of the state vectors from the measurement blade, as rows.</summary>
    public RealMatrix ErrorVectors
        => DenseMatrix.OfRowVectors(StateVectors.EnumerateRows().Select(MeasurementBlade.RejectVector).ToArray());

    /// <summary>The updated covariance: the inner products of the error vectors.</summary>
    public Covariance Covariance => new(ErrorVectors);

    /// <summary>The logarithm of the density of the measurement.</summary>
    public double LogLikelihood
    {
        get
        {
            var y = DataVector;

            return -0.5 * (y.DotProduct(y) + Innovation.Count * Math.Log(2 * Math.PI)) - Math.Log(Math.Abs(MeasurementBlade.Weight));
        }
    }
}
