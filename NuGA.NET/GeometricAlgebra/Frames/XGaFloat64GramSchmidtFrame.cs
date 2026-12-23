using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Frames;

using RealVector = Vector<double>;

/// <summary>
/// Represents a gram schmidt frame.
/// </summary>
public class XGaFloat64GramSchmidtFrame
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <param name="v3">The third v.</param>
    /// <returns>The resulting gram schmidt frame.</returns>
    public static XGaFloat64GramSchmidtFrame Create(LinFloat64Vector3D v1, LinFloat64Vector3D v2, LinFloat64Vector3D v3)
    {
        var array = new double[,]
        {
            { v1.X, v2.X, v3.X },
            { v1.Y, v2.Y, v3.Y },
            { v1.Z, v2.Z, v3.Z }
        };

        var matrix = Matrix<double>.Build.DenseOfArray(array);

        var qr = matrix.QR();

        var n1 = qr.R[0, 0];
        var n2 = qr.R[1, 1];
        var n3 = qr.R[2, 2];

        var e1 = n1 >= 0
            ? new[] { qr.Q[0, 0], qr.Q[1, 0], qr.Q[2, 0] }
            : new[] { -qr.Q[0, 0], -qr.Q[1, 0], -qr.Q[2, 0] };

        var e2 = n2 >= 0
            ? new[] { qr.Q[0, 1], qr.Q[1, 1], qr.Q[2, 1] }
            : new[] { -qr.Q[0, 1], -qr.Q[1, 1], -qr.Q[2, 1] };

        var e3 = n3 >= 0
            ? new[] { qr.Q[0, 2], qr.Q[1, 2], qr.Q[2, 2] }
            : new[] { -qr.Q[0, 2], -qr.Q[1, 2], -qr.Q[2, 2] };

        var directionNorms = new[] { n1.Abs(), n2.Abs(), n3.Abs() };
        var unitDirections = new[]
        {
            XGaFloat64Processor.Euclidean.Vector(e1),
            XGaFloat64Processor.Euclidean.Vector(e2),
            XGaFloat64Processor.Euclidean.Vector(e3)
        };

        return new XGaFloat64GramSchmidtFrame(directionNorms, unitDirections);
    }

    //public static XGaFloat64GramSchmidtFrame Create(params RealVector[] vArray)
    //{
    //    var n = Math.Max(
    //        vArray.Length,
    //        vArray.Max(v => v.Count)
    //    );

    //    var array = new double[n, n];

    //    for (var c = 0; c < vArray.Length; c++)
    //    {
    //        var v = vArray[c];

    //        for (var r = 0; r < v.Count; r++)
    //        {
    //            array[r, c] = v[r];
    //        }
    //    }

    //    var matrix = Matrix<double>.Build.DenseOfArray(array);

    //    var qr = matrix.QR();

    //    var directionNorms = new double[n];
    //    var unitDirections = new XGaFloat64Vector[n];

    //    for (var c = 0; c < n; c++)
    //    {
    //        var directionNorm = qr.R[c, c];
    //        var unitDirection = new double[n];

    //        if (directionNorm >= 0)
    //        {
    //            for (var r = 0; r < n; r++)
    //                unitDirection[r] = qr.Q[r, c];
    //        }
    //        else
    //        {
    //            directionNorm = -directionNorm;

    //            for (var r = 0; r < n; r++)
    //                unitDirection[r] = -qr.Q[r, c];
    //        }

    //        directionNorms[c] = directionNorm;
    //        unitDirections[c] = XGaFloat64Processor.Euclidean.Vector(unitDirection);
    //    }

    //    return new XGaFloat64GramSchmidtFrame(directionNorms, unitDirections);
    //}

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="vArray">The v array.</param>
    /// <returns>The resulting gram schmidt frame.</returns>
    public static XGaFloat64GramSchmidtFrame Create(params RealVector[] vArray)
    {
        var n = Math.Max(
            vArray.Length,
            vArray.Max(v => v.Count)
        );

        var array = new double[n, n];

        for (var c = 0; c < vArray.Length; c++)
        {
            var v = vArray[c];

            foreach (var (r, s) in v.EnumerateIndexed())
            {
                array[r, c] = s;
            }
        }

        var matrix = Matrix<double>.Build.DenseOfArray(array);

        var qr = matrix.QR();

        var directionNorms = new double[n];
        var unitDirections = new XGaFloat64Vector[n];

        for (var c = 0; c < n; c++)
        {
            var directionNorm = qr.R[c, c];
            var unitDirection = new double[n];

            if (directionNorm >= 0)
            {
                for (var r = 0; r < n; r++)
                    unitDirection[r] = qr.Q[r, c];
            }
            else
            {
                directionNorm = -directionNorm;

                for (var r = 0; r < n; r++)
                    unitDirection[r] = -qr.Q[r, c];
            }

            directionNorms[c] = directionNorm;
            unitDirections[c] = XGaFloat64Processor.Euclidean.Vector(unitDirection);
        }

        return new XGaFloat64GramSchmidtFrame(directionNorms, unitDirections);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="vArray">The v array.</param>
    /// <returns>The resulting gram schmidt frame.</returns>
    public static XGaFloat64GramSchmidtFrame Create(params XGaFloat64Vector[] vArray)
    {
        var n = Math.Max(
            vArray.Length,
            vArray.Max(v => v.VSpaceDimensions)
        );

        var array = new double[n, n];

        for (var c = 0; c < vArray.Length; c++)
        {
            var v = vArray[c];

            foreach (var (r, s) in v.IndexScalarPairs)
            {
                array[r, c] = s;
            }
        }

        var matrix = Matrix<double>.Build.DenseOfArray(array);

        var qr = matrix.QR();

        var directionNorms = new double[n];
        var unitDirections = new XGaFloat64Vector[n];

        for (var c = 0; c < n; c++)
        {
            var directionNorm = qr.R[c, c];
            var unitDirection = new double[n];

            if (directionNorm >= 0)
            {
                for (var r = 0; r < n; r++)
                    unitDirection[r] = qr.Q[r, c];
            }
            else
            {
                directionNorm = -directionNorm;

                for (var r = 0; r < n; r++)
                    unitDirection[r] = -qr.Q[r, c];
            }

            directionNorms[c] = directionNorm;
            unitDirections[c] = XGaFloat64Processor.Euclidean.Vector(unitDirection);
        }

        return new XGaFloat64GramSchmidtFrame(directionNorms, unitDirections);
    }


    private readonly double[] _directionNormsArray;
    /// <summary>
    /// Gets the direction norms.
    /// </summary>
    public IReadOnlyList<double> DirectionNorms
        => _directionNormsArray;

    /// <summary>
    /// Gets the unit directions.
    /// </summary>
    public IReadOnlyList<XGaFloat64Vector> UnitDirections { get; }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64GramSchmidtFrame(double[] directionNorms, IReadOnlyList<XGaFloat64Vector> unitDirections)
    {
        _directionNormsArray = directionNorms;
        UnitDirections = unitDirections;
    }


    /// <summary>
    /// Computes the clean norms.
    /// </summary>
    /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
    /// <returns>The resulting gram schmidt frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GramSchmidtFrame CleanNorms(double tolerance = Float64Utils.DefaultTolerance)
    {
        for (var i = 0; i < _directionNormsArray.Length; i++)
        {
            if (_directionNormsArray[i].IsNearZero(tolerance))
                _directionNormsArray[i] = 0d;
        }

        return this;
    }

    /// <summary>
    /// Gets the direction.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The direction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetDirection(int index)
    {
        return _directionNormsArray[index] * UnitDirections[index];
    }

    /// <summary>
    /// Gets the directions.
    /// </summary>
    /// <returns>The directions.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<XGaFloat64Vector> GetDirections()
    {
        return _directionNormsArray.Select(
            (t, i) => t * UnitDirections[i]
        );
    }

    /// <summary>
    /// Gets the curvature.
    /// This is the ratio of consecutive direction norms, which is the curvature of a curve when
    /// the frame is made from the derivatives of the curve with respect to its arc length.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The curvature.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetCurvature(int index)
    {
        return _directionNormsArray[index + 1] / _directionNormsArray[index];
    }

    /// <summary>
    /// Gets the curvatures.
    /// This is the ratio of consecutive direction norms, which is the curvature of a curve when
    /// the frame is made from the derivatives of the curve with respect to its arc length.
    /// </summary>
    /// <returns>The curvatures.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<double> GetCurvatures()
    {
        for (var i = 0; i < _directionNormsArray.Length - 1; i++)
            yield return _directionNormsArray[i + 1] / _directionNormsArray[i];
    }

    /// <summary>
    /// Gets the darboux blade.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The darboux blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetDarbouxBlade(int index)
    {
        var k = GetCurvature(index);
        var e1 = UnitDirections[index];
        var e2 = UnitDirections[index + 1];

        return k * e1.Op(e2).GetBivectorPart();
    }

    /// <summary>
    /// Gets the darboux blades.
    /// </summary>
    /// <returns>The darboux blades.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<XGaFloat64Bivector> GetDarbouxBlades()
    {
        for (var i = 0; i < _directionNormsArray.Length - 1; i++)
            yield return GetDarbouxBlade(i);
    }

    /// <summary>
    /// Gets the darboux bivector.
    /// </summary>
    /// <returns>The darboux bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetDarbouxBivector()
    {
        var metric = XGaFloat64Processor.Euclidean;

        return GetDarbouxBlades().Aggregate(
            metric.BivectorZero,
            (a, b) => a + b
        );
    }
}