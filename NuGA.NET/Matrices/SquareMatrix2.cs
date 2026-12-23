using System.Diagnostics;
using System.Runtime.CompilerServices;
using System.Text;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.Scalars;

namespace NuGA.NET.Matrices;

public sealed class SquareMatrix2 //: IAffineMap2D
{
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 CreateIdentityMatrix()
    {
        return new SquareMatrix2
        {
            Scalar00 = 1d,
            Scalar11 = 1d
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 CreateScalingMatrix2D(double sx, double sy)
    {
        return new SquareMatrix2
        {
            Scalar00 = sx,
            Scalar11 = sy
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 CreateScalingMatrix2D(double s)
    {
        return new SquareMatrix2
        {
            Scalar00 = s,
            Scalar11 = s
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 CreateXReflectionMatrix2D()
    {
        return new SquareMatrix2
        {
            Scalar00 = 1d,
            Scalar11 = -1d
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 CreateYReflectionMatrix2D()
    {
        return new SquareMatrix2
        {
            Scalar00 = -1d,
            Scalar11 = 1d
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 CreateOriginReflectionMatrix2D()
    {
        return new SquareMatrix2
        {
            Scalar00 = -1d,
            Scalar11 = -1d
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 CreateRotationMatrix2D(ILinFloat64Angle angle)
    {
        var m = new SquareMatrix2();

        var cosAngle = angle.Cos();
        var sinAngle = angle.Sin();

        m.Scalar00 = cosAngle;
        m.Scalar10 = sinAngle;
        m.Scalar01 = -sinAngle;
        m.Scalar11 = cosAngle;

        return m;
    }

    public static SquareMatrix2 CreateAxisToVectorRotationMatrix2D(LinBasisVector axis, LinFloat64Vector2D unitVector)
    {
        return CreateVectorToVectorRotationMatrix2D(axis.ToLinVector2D(), unitVector);
    }

    public static SquareMatrix2 CreateVectorToAxisRotationMatrix2D(LinFloat64Vector2D unitVector, LinBasisVector axis)
    {
        return CreateVectorToVectorRotationMatrix2D(unitVector, axis.ToLinVector2D());
    }

    public static SquareMatrix2 CreateVectorToVectorRotationMatrix2D(LinFloat64Vector2D unitVector1, LinFloat64Vector2D unitVector2)
    {
        // In the plane the cosine and sine are the dot and cross products, for every pair of directions.
        double x1 = unitVector1.X, y1 = unitVector1.Y;
        double x2 = unitVector2.X, y2 = unitVector2.Y;

        var cosAngle = x1 * x2 + y1 * y2;
        var sinAngle = x1 * y2 - y1 * x2;
        var length = Float64Utils.Hypot(cosAngle, sinAngle);

        if (length == 0d || !double.IsFinite(length))
            throw new ArgumentException("The two vectors must be finite and nonzero.");

        cosAngle /= length;
        sinAngle /= length;

        return new SquareMatrix2
        {
            Scalar00 = cosAngle,
            Scalar10 = sinAngle,
            Scalar01 = -sinAngle,
            Scalar11 = cosAngle
        };
    }
    
    /// <summary>
    /// Create an affine homogeneous transformation matrix given the columns
    /// </summary>
    public static SquareMatrix2 CreateAffineFromColumns(Float64Scalar c1)
    {
        return new SquareMatrix2()
        {
            Scalar00 = c1,
            Scalar10 = Float64Scalar.Zero,

            Scalar01 = Float64Scalar.Zero,
            Scalar11 = Float64Scalar.One
        };
    }

    /// <summary>
    /// Create an affine homogeneous transformation matrix given the columns
    /// </summary>
    public static SquareMatrix2 CreateAffineFromColumns(Float64Scalar c1, Float64Scalar c2)
    {
        return new SquareMatrix2()
        {
            Scalar00 = c1,
            Scalar10 = Float64Scalar.Zero,

            Scalar01 = c2,
            Scalar11 = Float64Scalar.One
        };
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 operator -(SquareMatrix2 m1)
    {
        Debug.Assert(m1.IsValid());

        return new SquareMatrix2
        {
            Scalar00 = -m1.Scalar00,
            Scalar10 = -m1.Scalar10,
            Scalar01 = -m1.Scalar01,
            Scalar11 = -m1.Scalar11
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 operator +(SquareMatrix2 m1, SquareMatrix2 m2)
    {
        Debug.Assert(m1.IsValid() && m2.IsValid());

        return new SquareMatrix2
        {
            Scalar00 = m1.Scalar00 + m2.Scalar00,
            Scalar10 = m1.Scalar10 + m2.Scalar10,
            Scalar01 = m1.Scalar01 + m2.Scalar01,
            Scalar11 = m1.Scalar11 + m2.Scalar11
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 operator -(SquareMatrix2 m1, SquareMatrix2 m2)
    {
        Debug.Assert(m1.IsValid() && m2.IsValid());

        return new SquareMatrix2
        {
            Scalar00 = m1.Scalar00 - m2.Scalar00,
            Scalar10 = m1.Scalar10 - m2.Scalar10,
            Scalar01 = m1.Scalar01 - m2.Scalar01,
            Scalar11 = m1.Scalar11 - m2.Scalar11
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator *(SquareMatrix2 m, LinFloat64Vector2D vector)
    {
        var x = vector.X;
        var y = vector.Y;

        return LinFloat64Vector2D.Create(m.Scalar00 * x + m.Scalar01 * y,
            m.Scalar10 * x + m.Scalar11 * y);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator *(LinFloat64Vector2D vector, SquareMatrix2 m)
    {
        var x = vector.X;
        var y = vector.Y;

        return LinFloat64Vector2D.Create(m.Scalar00 * x + m.Scalar10 * y,
            m.Scalar01 * x + m.Scalar11 * y);
    }

    public static SquareMatrix2 operator *(SquareMatrix2 m1, SquareMatrix2 m2)
    {
        Debug.Assert(m1.IsValid() && m2.IsValid());

        return new SquareMatrix2
        {
            Scalar00 =
                m1.Scalar00 * m2.Scalar00 +
                m1.Scalar01 * m2.Scalar10,

            Scalar10 =
                m1.Scalar10 * m2.Scalar00 +
                m1.Scalar11 * m2.Scalar10,

            Scalar01 =
                m1.Scalar00 * m2.Scalar01 +
                m1.Scalar01 * m2.Scalar11,

            Scalar11 =
                m1.Scalar10 * m2.Scalar01 +
                m1.Scalar11 * m2.Scalar11
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 operator *(SquareMatrix2 m1, double s)
    {
        Debug.Assert(m1.IsValid() && double.IsNaN(s));

        return new SquareMatrix2
        {
            Scalar00 = m1.Scalar00 * s,
            Scalar10 = m1.Scalar10 * s,
            Scalar01 = m1.Scalar01 * s,
            Scalar11 = m1.Scalar11 * s
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 operator *(double s, SquareMatrix2 m1)
    {
        Debug.Assert(m1.IsValid() && !double.IsNaN(s));

        return new SquareMatrix2
        {
            Scalar00 = s * m1.Scalar00,
            Scalar10 = s * m1.Scalar10,
            Scalar01 = s * m1.Scalar01,
            Scalar11 = s * m1.Scalar11
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 operator /(SquareMatrix2 m1, double s)
    {
        Debug.Assert(m1.IsValid() && !double.IsNaN(s));

        s = 1d / s;

        return new SquareMatrix2
        {
            Scalar00 = m1.Scalar00 * s,
            Scalar10 = m1.Scalar10 * s,
            Scalar01 = m1.Scalar01 * s,
            Scalar11 = m1.Scalar11 * s
        };
    }


    public double Scalar00 { get; set; }

    public double Scalar01 { get; set; }

    public double Scalar10 { get; set; }

    public double Scalar11 { get; set; }


    public double this[int i, int j]
    {
        get
        {
            return i switch
            {
                0 => j switch
                {
                    0 => Scalar00,
                    1 => Scalar01,
                    _ => throw new IndexOutOfRangeException(nameof(j))
                },

                1 => j switch
                {
                    0 => Scalar10,
                    1 => Scalar11,
                    _ => throw new IndexOutOfRangeException(nameof(j))
                },

                _ =>
                    throw new IndexOutOfRangeException(nameof(i))
            };
        }
        set
        {
            Debug.Assert(!double.IsNaN(value));

            switch (i)
            {
                case 0 when j == 0:
                    Scalar00 = value;
                    break;
                case 0 when j == 1:
                    Scalar01 = value;
                    break;

                case 1 when j == 0:
                    Scalar10 = value;
                    break;
                case 1 when j == 1:
                    Scalar11 = value;
                    break;

                default:
                    throw new IndexOutOfRangeException();
            }
        }
    }

    /// <summary>
    /// The squared Frobenius norm of this matrix
    /// </summary>
    public double FNormSquared
        => Scalar00 * Scalar00 +
           Scalar01 * Scalar01 +
           Scalar10 * Scalar10 +
           Scalar11 * Scalar11;

    /// <summary>
    /// The Frobenius norm of this matrix
    /// </summary>
    public double FNorm
        => Math.Sqrt(FNormSquared);

    public double Determinant
        => Scalar00 * Scalar11 - Scalar01 * Scalar10;


    public SquareMatrix2()
    {
    }

    public SquareMatrix2(SquareMatrix2 m1)
    {
        Scalar00 = m1.Scalar00;
        Scalar01 = m1.Scalar01;

        Scalar10 = m1.Scalar10;
        Scalar11 = m1.Scalar11;
    }

    public SquareMatrix2(double[,] m1)
    {
        Scalar00 = m1[0, 0];
        Scalar01 = m1[0, 1];

        Scalar10 = m1[1, 0];
        Scalar11 = m1[1, 1];
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return Scalar00.IsValid() &&
               Scalar01.IsValid() &&
               Scalar10.IsValid() &&
               Scalar11.IsValid();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsAffine2D()
    {
        return IsValid();
    }
    
    public bool IsIdentity()
    {
        if (!Scalar00.IsOne()) return false;
        if (!Scalar10.IsZero()) return false;

        if (!Scalar01.IsZero()) return false;
        if (!Scalar11.IsOne()) return false;

        return true;
    }

    public bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        if (!Scalar00.IsNearOne(tolerance)) return false;
        if (!Scalar10.IsNearZero(tolerance)) return false;

        if (!Scalar01.IsNearZero(tolerance)) return false;
        if (!Scalar11.IsNearOne(tolerance)) return false;

        return true;
    }

    public SquareMatrix2 NearestOrthogonalMatrix()
    {
        // Newton's iteration for the orthogonal polar factor. The Frobenius scaling makes the
        // number of steps independent of the size of the matrix, and convergence is quadratic,
        // so a relative step below 1e-9 leaves an error below the rounding unit.
        var r1 = new SquareMatrix2(this);

        for (var i = 0; i < 100; i++)
        {
            var inverse = r1.InverseTranspose();
            double norm = r1.FNorm;
            double inverseNorm = inverse.FNorm;
            var scale = Math.Sqrt(inverseNorm / norm);

            var r2 = new SquareMatrix2();
            var change = 0d;
            for (var row = 0; row < 2; row++)
                for (var col = 0; col < 2; col++)
                {
                    double value = 0.5d * (scale * r1[row, col] + inverse[row, col] / scale);
                    double difference = value - r1[row, col];

                    r2[row, col] = value;
                    change += difference * difference;
                }

            r1 = r2;

            if (change <= 1e-18) break;
        }

        return r1;
    }

    /// <summary>
    /// https://github.com/mmp/pbrt-v2/blob/master/src/core/transform.cpp
    /// </summary>
    public SquareMatrix2 Inverse()
    {
        // Gaussian elimination with complete pivoting: move the largest entry to position (0, 0).
        var maxAbs = Math.Max(
            Math.Max(Math.Abs(Scalar00), Math.Abs(Scalar01)),
            Math.Max(Math.Abs(Scalar10), Math.Abs(Scalar11))
        );

        var swapRows = Math.Max(Math.Abs(Scalar10), Math.Abs(Scalar11)) >= maxAbs;
        var swapCols = swapRows
            ? Math.Abs(Scalar11) >= maxAbs
            : Math.Abs(Scalar01) >= maxAbs;

        var r = swapRows ? 1 : 0;
        var c = swapCols ? 1 : 0;

        var a = this[r, c];
        var b = this[r, 1 - c];
        var e = this[1 - r, c];
        var d = this[1 - r, 1 - c];

        var ratioB = b / a;
        var schur = d - e * ratioB;

        if (!(maxAbs > 0d) || schur == 0d || !double.IsFinite(schur))
            throw new InvalidOperationException("Singular matrix");

        var i11 = 1d / schur;
        var i10 = -(e / a) / schur;
        var i01 = -ratioB / schur;
        var i00 = (1d - b * i10) / a;

        // The inverse of P A Q is Q⁻¹ A⁻¹ P⁻¹: row swaps become column swaps.
        var inverse = new SquareMatrix2();
        inverse[c, r] = i00;
        inverse[c, 1 - r] = i01;
        inverse[1 - c, r] = i10;
        inverse[1 - c, 1 - r] = i11;

        return inverse;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SquareMatrix2 SelfTranspose()
    {
        (Scalar01, Scalar10) = (Scalar10, Scalar01);

        return this;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SquareMatrix2 Transpose()
    {
        var m = new SquareMatrix2
        {
            Scalar00 = Scalar00,
            Scalar01 = Scalar10,

            Scalar10 = Scalar01,
            Scalar11 = Scalar11
        };

        return m;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SquareMatrix2 InverseTranspose()
    {
        return Inverse().SelfTranspose();
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SquareMatrix2 GetSquareMatrix2()
    {
        return new SquareMatrix2(this);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SquareMatrix3 GetSquareMatrix3()
    {
        return new SquareMatrix3()
        {
            Scalar00 = Scalar00,
            Scalar01 = Scalar10,

            Scalar10 = Scalar01,
            Scalar11 = Scalar11,

            Scalar22 = 1d
        };
    }

    public double[,] GetArray2D()
    {
        var array = new double[3, 3];

        array[0, 0] = Scalar00;
        array[1, 0] = Scalar10;

        array[0, 1] = Scalar01;
        array[1, 1] = Scalar11;

        return array;
    }

    public bool SwapsHandedness
        => Determinant < 0;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D MapPoint(LinFloat64Vector2D point)
    {
        Debug.Assert(IsAffine2D());

        return LinFloat64Vector2D.Create(Scalar00 * point.X + Scalar01 * point.Y,
            Scalar10 * point.X + Scalar11 * point.Y);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D MapVector(LinFloat64Vector2D vector)
    {
        Debug.Assert(IsAffine2D());

        return LinFloat64Vector2D.Create(Scalar00 * vector.X + Scalar01 * vector.Y,
            Scalar10 * vector.X + Scalar11 * vector.Y);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D MapNormal(LinFloat64Vector2D normal)
    {
        return InverseTranspose().MapVector(normal);
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public IAffineMap2D GetInverseAffineMap()
    //{
    //    return Inverse();
    //}

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return new StringBuilder()
            .AppendLine("[")
            .AppendLine($"   {Scalar00:G}, {Scalar01:G};")
            .AppendLine($"   {Scalar10:G}, {Scalar11:G};")
            .AppendLine("]")
            .ToString();
    }
}

//public sealed class SquareMatrix2
//{
//    public static SquareMatrix2 operator -(SquareMatrix2 m1)
//    {
//        Debug.Assert(!m1.HasNaNComponent);

//        var m = new SquareMatrix2
//        {
//            _items =
//            {
//                [0] = -m1._items[0],
//                [1] = -m1._items[1],
//                [2] = -m1._items[2],
//                [3] = -m1._items[3]
//            }
//        };

//        return m;
//    }

//    public static SquareMatrix2 operator +(SquareMatrix2 m1, SquareMatrix2 m2)
//    {
//        Debug.Assert(!m1.HasNaNComponent && !m2.HasNaNComponent);

//        var m = new SquareMatrix2
//        {
//            _items =
//            {
//                [0] = m1._items[0] + m2._items[0],
//                [1] = m1._items[1] + m2._items[1],
//                [2] = m1._items[2] + m2._items[2],
//                [3] = m1._items[3] + m2._items[3]
//            }
//        };

//        return m;
//    }

//    public static SquareMatrix2 operator -(SquareMatrix2 m1, SquareMatrix2 m2)
//    {
//        Debug.Assert(!m1.HasNaNComponent && !m2.HasNaNComponent);

//        var m = new SquareMatrix2
//        {
//            _items =
//            {
//                [0] = m1._items[0] - m2._items[0],
//                [1] = m1._items[1] - m2._items[1],
//                [2] = m1._items[2] - m2._items[2],
//                [3] = m1._items[3] - m2._items[3]
//            }
//        };

//        return m;
//    }

//    public static SquareMatrix2 operator *(SquareMatrix2 m1, SquareMatrix2 m2)
//    {
//        Debug.Assert(!m1.HasNaNComponent && !m2.HasNaNComponent);

//        var m = new SquareMatrix2
//        {
//            _items =
//            {
//                [0] = m1._items[0] * m2._items[0] +
//                      m1._items[2] * m2._items[1],
//                [1] = m1._items[1] * m2._items[0] +
//                      m1._items[3] * m2._items[1],
//                [2] = m1._items[0] * m2._items[2] +
//                      m1._items[2] * m2._items[3],
//                [3] = m1._items[1] * m2._items[2] +
//                      m1._items[3] * m2._items[3]
//            }
//        };


//        return m;
//    }

//    public static SquareMatrix2 operator *(SquareMatrix2 m1, double s)
//    {
//        Debug.Assert(!m1.HasNaNComponent && !double.IsNaN(s));

//        var m = new SquareMatrix2
//        {
//            _items =
//            {
//                [0] = s * m1._items[0],
//                [1] = s * m1._items[1],
//                [2] = s * m1._items[2],
//                [3] = s * m1._items[3]
//            }
//        };

//        return m;
//    }

//    public static SquareMatrix2 operator *(double s, SquareMatrix2 m1)
//    {
//        Debug.Assert(!m1.HasNaNComponent && !double.IsNaN(s));

//        var m = new SquareMatrix2
//        {
//            _items =
//            {
//                [0] = s * m1._items[0],
//                [1] = s * m1._items[1],
//                [2] = s * m1._items[2],
//                [3] = s * m1._items[3]
//            }
//        };

//        return m;
//    }

//    public static SquareMatrix2 operator /(SquareMatrix2 m1, double s)
//    {
//        Debug.Assert(!m1.HasNaNComponent && !double.IsNaN(s));

//        Debug.Assert(!s.IsAlmostZero());

//        s = 1.0d / s;

//        var m = new SquareMatrix2
//        {
//            _items =
//            {
//                [0] = s * m1._items[0],
//                [1] = s * m1._items[1],
//                [2] = s * m1._items[2],
//                [3] = s * m1._items[3]
//            }
//        };

//        return m;
//    }


//    private readonly double[] _items = new double[4];


//    /// <summary>
//    /// Get or set an item in this matrix using column-major order indexing
//    /// </summary>
//    /// <param name="index"></param>
//    /// <returns></returns>
//    public double this[int index]
//    {
//        get => _items[index];
//        set
//        {
//            Debug.Assert(!double.IsNaN(value));

//            _items[index] = value;
//        }
//    }

//    public double this[int i, int j]
//    {
//        get
//        {
//            Debug.Assert(i is >= 0 and <= 1 && j is >= 0 and <= 1);

//            return _items[i + (j << 1)];
//        }
//        set
//        {
//            Debug.Assert(i is >= 0 and <= 1 && j is >= 0 and <= 1 && !double.IsNaN(value));

//            _items[i + (j << 1)] = value;
//        }
//    }

//    /// <summary>
//    /// The squared Frobenius norm of this matrix
//    /// </summary>
//    public double FNormSquared
//    {
//        get { return _items.Sum(t => t * t); }
//    }

//    /// <summary>
//    /// The Frobenius norm of this matrix
//    /// </summary>
//    public double FNorm
//    {
//        get { return Math.Sqrt(_items.Sum(t => t * t)); }
//    }

//    public bool HasNaNComponent => _items.Any(double.IsNaN);

//    public double Determinant => _items[0] * _items[3] - _items[2] * _items[1];


//    public SquareMatrix2()
//    {

//    }

//    public SquareMatrix2(SquareMatrix2 m1)
//    {
//        _items[0] = m1._items[0];
//        _items[1] = m1._items[1];

//        _items[2] = m1._items[2];
//        _items[3] = m1._items[3];
//    }


//}