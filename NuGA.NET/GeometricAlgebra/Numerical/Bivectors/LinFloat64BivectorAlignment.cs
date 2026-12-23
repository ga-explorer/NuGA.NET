using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Matrices;

namespace NuGA.NET.GeometricAlgebra.Numerical.Bivectors;

/// <summary>
/// Represents a linear bivector alignment.
/// </summary>
public sealed class LinFloat64BivectorAlignment
{
    /// <summary>
    /// Represents a result.
    /// </summary>
    public class Result
    {
        /// <summary>
        /// Gets or sets the simple rotor 1.
        /// </summary>
        public Matrix<double> SimpleRotor1 { get; init; }

        /// <summary>
        /// Gets or sets the simple rotor 2.
        /// </summary>
        public Matrix<double> SimpleRotor2 { get; init; }

        /// <summary>
        /// Gets or sets the composite rotor.
        /// </summary>
        public Matrix<double> CompositeRotor { get; init; }
    }
    

    /// <summary>
    /// Computes the example 1.
    /// </summary>
    public static void Example1()
    {
        // Define two simple bivectors
        var b1 = CreateBivector(1, 0, 0, 0, 0, 0); // e12 plane
        var b2 = CreateBivector(0, 0, 0, 0, 0, 1); // e34 plane
        
        // Compute geodesic rotation
        var result = ComputeGeodesicRotation(b1, b2);
        
        Console.WriteLine("R1 Matrix:");
        Console.WriteLine(result.SimpleRotor1.ToString());
        Console.WriteLine();
        Console.WriteLine("R2 Matrix:");
        Console.WriteLine(result.SimpleRotor2.ToString());
        Console.WriteLine();
        Console.WriteLine("Composite Rotation R = R2*R1:");
        Console.WriteLine(result.CompositeRotor.ToString());
    }
    
    /// <summary>
    /// Computes the example.
    /// </summary>
    public static void Example()
    {
        var ga = XGaFloat64Processor.Euclidean;
        var rg = new Random(10);

        var u1 = 
            XGaFloat64VectorUtils.ToXGaVector((IEnumerable<double>)rg.GetFloat64Array1D(4), ga);

        var u2 = 
            XGaFloat64VectorUtils.ToXGaVector((IEnumerable<double>)rg.GetFloat64Array1D(4), ga);

        var v1 = 
            XGaFloat64VectorUtils.ToXGaVector((IEnumerable<double>)rg.GetFloat64Array1D(4), ga);

        var v2 = 
            XGaFloat64VectorUtils.ToXGaVector((IEnumerable<double>)rg.GetFloat64Array1D(4), ga);

        // Define two simple bivectors
        var b1 = ToVector(u1.Op(v1).DivideByMagnitude());
        var b2 = ToVector(u2.Op(v2).DivideByMagnitude());
        
        // Compute geodesic rotation
        var result = ComputeGeodesicRotation(b1, b2);
        
        Console.WriteLine("R1 Matrix:");
        Console.WriteLine(result.SimpleRotor1.ToString());
        Console.WriteLine();
        Console.WriteLine("R2 Matrix:");
        Console.WriteLine(result.SimpleRotor2.ToString());
        Console.WriteLine();
        Console.WriteLine("Composite Rotation R = R2*R1:");
        Console.WriteLine(result.CompositeRotor.ToString());
    }

    private static Vector<double> ToVector(XGaFloat64Bivector bv)
    {
        return CreateBivector(bv[0, 1], bv[0, 2], bv[0, 3], bv[1, 2], bv[1, 3], bv[2, 3]);
    }

    /// <summary>
    /// Represents a bivector in 4D as a 6-component vector
    /// (basis: e12, e13, e14, e23, e24, e34)
    /// </summary>
    /// <param name="e12">The Euclidean 12.</param>
    /// <param name="e13">The Euclidean 13.</param>
    /// <param name="e14">The Euclidean 14.</param>
    /// <param name="e23">The Euclidean 23.</param>
    /// <param name="e24">The Euclidean 24.</param>
    /// <param name="e34">The Euclidean 34.</param>
    /// <returns>The bivector.</returns>
    public static Vector<double> CreateBivector(double e12, double e13, double e14, double e23, double e24, double e34)
    {
        return DenseVector.OfArray([e12, e13, e14, e23, e24, e34]);
    }
    
    /// <summary>
    /// Convert bivector to antisymmetric matrix representation
    /// </summary>
    /// <param name="bivector">The bivector.</param>
    /// <returns>The resulting matrix.</returns>
    public static Matrix<double> BivectorToMatrix(Vector<double> bivector)
    {
        var b = DenseMatrix.Create(4, 4, 0.0);
        b[0, 1] = bivector[0];  // e12
        b[0, 2] = bivector[1];  // e13
        b[0, 3] = bivector[2];  // e14
        b[1, 2] = bivector[3];  // e23
        b[1, 3] = bivector[4];  // e24
        b[2, 3] = bivector[5];  // e34
        
        // Make antisymmetric
        for (var i = 0; i < 4; i++)
        for (var j = i + 1; j < 4; j++)
            b[j, i] = -b[i, j];
                
        return b;
    }
    
    /// <summary>
    /// Normalize bivector
    /// </summary>
    /// <param name="bivector">The bivector.</param>
    /// <returns>The resulting vector.</returns>
    public static Vector<double> NormalizeBivector(Vector<double> bivector)
    {
        return bivector / bivector.L2Norm();
    }
    
    /// <summary>
    /// Computes the shortest rotation taking the direction of a bivector to the direction of
    /// another one, as the product of two commuting simple rotations in orthogonal planes.
    /// </summary>
    /// <param name="b1">The source bivector.</param>
    /// <param name="b2">The target bivector.</param>
    /// <returns>
    /// The rotation matrices acting on column vectors. The composite matrix R satisfies
    /// R M1 transpose(R) = M2, with M1 and M2 the matrices of the unit bivectors.
    /// </returns>
    /// <exception cref="ArgumentException">
    /// Thrown if a bivector is zero, or if no rotation takes one bivector to the other. This never
    /// happens for two simple bivectors.
    /// </exception>
    public static Result ComputeGeodesicRotation(Vector<double> b1, Vector<double> b2)
    {
        var (plane1, angle1, plane2, angle2) =
            BivectorAlignment4D.GetSimpleRotations(b1.ToArray(), b2.ToArray());

        var r1 = DenseMatrix.OfArray(BivectorAlignment4D.ToRotationMatrix(plane1, angle1));
        var r2 = DenseMatrix.OfArray(BivectorAlignment4D.ToRotationMatrix(plane2, angle2));

        return new Result
        {
            SimpleRotor1 = r1,
            SimpleRotor2 = r2,
            CompositeRotor = r2 * r1
        };
    }
}
