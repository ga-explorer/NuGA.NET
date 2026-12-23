using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;

namespace NuGA.NET.GeometricAlgebra.Numerical.Bivectors
{
    /// <summary>
    /// Represents a bivector.
    /// </summary>
    public class Bivector
    {
        /// <summary>
        /// The coefficients of the bivector on the basis e12, e13, e14, e23, e24, e34.
        /// </summary>
        public double E12, E13, E14, E23, E24, E34;

        /// <summary>
        /// Initializes a new instance of the <c>Bivector</c> type.
        /// </summary>
        /// <param name="e12">The Euclidean 12.</param>
        /// <param name="e13">The Euclidean 13.</param>
        /// <param name="e14">The Euclidean 14.</param>
        /// <param name="e23">The Euclidean 23.</param>
        /// <param name="e24">The Euclidean 24.</param>
        /// <param name="e34">The Euclidean 34.</param>
        public Bivector(double e12, double e13, double e14, double e23, double e24, double e34)
        {
            (E12, E13, E14, E23, E24, E34) = (e12, e13, e14, e23, e24, e34);
            Normalize();
        }

        /// <summary>
        /// Normalizes the given operand.
        /// </summary>
        public void Normalize()
        {
            var norm = Norm();
            if (!(norm > 1e-12)) return;

            E12 /= norm; 
            E13 /= norm; 
            E14 /= norm; 
            E23 /= norm; 
            E24 /= norm; 
            E34 /= norm;
        }

        /// <summary>
        /// Computes the metric norm sqrt(|A Ã|) of this element.
        /// </summary>
        /// <returns>The resulting double.</returns>
        public double Norm() => Math.Sqrt(E12*E12 + E13*E13 + E14*E14 + E23*E23 + E24*E24 + E34*E34);

        /// <summary>
        /// Computes the from rotation plane.
        /// </summary>
        /// <param name="u">The u.</param>
        /// <param name="v">The vector.</param>
        /// <returns>The resulting bivector.</returns>
        public static Bivector FromRotationPlane(Vector<double> u, Vector<double> v)
        {
            var b = new Bivector(0,0,0,0,0,0);
            var uv = u.ToColumnMatrix() * v.ToRowMatrix() - v.ToColumnMatrix() * u.ToRowMatrix();
            b.E12 = uv[0,1]; b.E13 = uv[0,2]; b.E14 = uv[0,3];
            b.E23 = uv[1,2]; b.E24 = uv[1,3]; b.E34 = uv[2,3];
            b.Normalize();
            return b;
        }

        /// <summary>
        /// Tests if this bivector is a 2-blade.
        /// </summary>
        /// <param name="tolerance">The tolerance, relative to the squared norm.</param>
        /// <returns>True if this bivector is the outer product of two vectors.</returns>
        public bool IsSimple(double tolerance = 1e-10)
        {
            var norm = Norm();

            return Math.Abs(E12 * E34 - E13 * E24 + E14 * E23) <= tolerance * norm * norm;
        }

        /// <summary>
        /// Converts this object to a skew symmetric.
        /// </summary>
        /// <returns>The skew symmetric.</returns>
        public Matrix<double> ToSkewSymmetric()
        {
            var m = DenseMatrix.Create(4, 4, 0.0);

            m[0,1] = E12; m[1,0] = -E12;
            m[0,2] = E13; m[2,0] = -E13;
            m[0,3] = E14; m[3,0] = -E14;
            m[1,2] = E23; m[2,1] = -E23;
            m[1,3] = E24; m[3,1] = -E24;
            m[2,3] = E34; m[3,2] = -E34;

            return m;
        }

        /// <summary>
        /// Computes the from skew symmetric.
        /// </summary>
        /// <param name="m">The m.</param>
        /// <returns>The resulting bivector.</returns>
        public static Bivector FromSkewSymmetric(Matrix<double> m)
        {
            return new Bivector(m[0,1], m[0,2], m[0,3], m[1,2], m[1,3], m[2,3]);
        }

        /// <inheritdoc />
        public override string ToString() => $"({E12:F4}, {E13:F4}, {E14:F4}, {E23:F4}, {E24:F4}, {E34:F4})";
    }

    /// <summary>
    /// Represents a simple rotation.
    /// </summary>
    public class SimpleRotation
    {
        /// <summary>
        /// Gets the u.
        /// </summary>
        public Vector<double> U { get; }
        /// <summary>
        /// Gets the v.
        /// </summary>
        public Vector<double> V { get; }
        /// <summary>
        /// Gets the angle.
        /// </summary>
        public double Angle { get; }

        /// <summary>
        /// Initializes a new instance of the <c>SimpleRotation</c> type.
        /// </summary>
        /// <param name="u">The u.</param>
        /// <param name="v">The vector.</param>
        /// <param name="angle">The angle.</param>
        public SimpleRotation(Vector<double> u, Vector<double> v, double angle)
        {
            U = u.Normalize(2);
            V = v.Normalize(2);
            Angle = angle;
            // Ensure orthonormal
            if (Math.Abs(U.DotProduct(V)) > 1e-10)
                throw new ArgumentException("Rotation plane vectors must be orthogonal.");
        }

        /// <summary>
        /// Converts this object to a matrix.
        /// </summary>
        /// <returns>The matrix.</returns>
        public Matrix<double> ToMatrix()
        {
            double[] plane =
            [
                U[0] * V[1] - U[1] * V[0],
                U[0] * V[2] - U[2] * V[0],
                U[0] * V[3] - U[3] * V[0],
                U[1] * V[2] - U[2] * V[1],
                U[1] * V[3] - U[3] * V[1],
                U[2] * V[3] - U[3] * V[2]
            ];

            return DenseMatrix.OfArray(
                BivectorAlignment4D.ToRotationMatrix(plane, Angle)
            );
        }
    }

    /// <summary>
    /// A mutable builder that accumulates terms and produces a geodesic rotation. Composers are the low-level engine behind all products and sums.
    /// </summary>
    public class GeodesicRotationComposer
    {
        /// <summary>
        /// Gets or sets the r 1.
        /// </summary>
        public SimpleRotation R1 { get; private set; }

        /// <summary>
        /// Gets or sets the r 2.
        /// </summary>
        public SimpleRotation R2 { get; private set; }

        /// <summary>
        /// Gets or sets the total rotation.
        /// </summary>
        public Matrix<double> TotalRotation { get; private set; }


        /// <summary>
        /// Computes the decompose.
        /// </summary>
        /// <param name="b1">The first b.</param>
        /// <param name="b2">The second b.</param>
        /// <param name="error">The error.</param>
        /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
        public bool Decompose(Bivector b1, Bivector b2, out string error)
        {
            error = string.Empty;

            try
            {
                if (b1.Norm() < 1e-12 || b2.Norm() < 1e-12)
                {
                    error = "Bivectors must be non-zero.";
                    return false;
                }

                var (plane1, angle1, plane2, angle2) =
                    BivectorAlignment4D.GetSimpleRotations(
                        [b1.E12, b1.E13, b1.E14, b1.E23, b1.E24, b1.E34],
                        [b2.E12, b2.E13, b2.E14, b2.E23, b2.E24, b2.E34]
                    );

                R1 = CreateSimpleRotation(plane1, angle1);
                R2 = CreateSimpleRotation(plane2, angle2);
                TotalRotation = R2.ToMatrix() * R1.ToMatrix();

                return true;
            }
            catch (Exception ex)
            {
                error = "Exception in decomposition: " + ex.Message;
                return false;
            }
        }

        private static SimpleRotation CreateSimpleRotation(double[] plane, double angle)
        {
            var (u, v) = BivectorAlignment4D.GetPlaneBasis(plane);

            return new SimpleRotation(
                Vector<double>.Build.DenseOfArray(u),
                Vector<double>.Build.DenseOfArray(v),
                angle
            );
        }

        // Validation
        /// <summary>
        /// Validates the given operand.
        /// </summary>
        /// <param name="b1">The first b.</param>
        /// <param name="b2">The second b.</param>
        /// <param name="msg">The msg.</param>
        /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
        public bool Validate(Bivector b1, Bivector b2, out string msg)
        {
            msg = string.Empty;

            var r1Mat = R1.ToMatrix();
            var r2Mat = R2.ToMatrix();
            var r = r2Mat * r1Mat;

            // Check orthogonality
            var i = DenseMatrix.CreateIdentity(4);
            if ((r * r.Transpose() - i).L2Norm() > 1e-8)
            {
                msg = "Composite rotation is not orthogonal.";
                return false;
            }

            // Transform B1: R B1 R^T
            var b1Mat = b1.ToSkewSymmetric();
            var b1Rotated = r * b1Mat * r.Transpose();
            var b1RotVec = new Bivector(b1Rotated[0,1], b1Rotated[0,2], b1Rotated[0,3],
                                        b1Rotated[1,2], b1Rotated[1,3], b1Rotated[2,3]);

            var diff = (b1RotVec.E12 - b2.E12) * (b1RotVec.E12 - b2.E12) +
                       (b1RotVec.E13 - b2.E13) * (b1RotVec.E13 - b2.E13) +
                       (b1RotVec.E14 - b2.E14) * (b1RotVec.E14 - b2.E14) +
                       (b1RotVec.E23 - b2.E23) * (b1RotVec.E23 - b2.E23) +
                       (b1RotVec.E24 - b2.E24) * (b1RotVec.E24 - b2.E24) +
                       (b1RotVec.E34 - b2.E34) * (b1RotVec.E34 - b2.E34);

            if (diff > 1e-8)
            {
                msg = $"Rotation does not map B1 to B2: diff = {Math.Sqrt(diff)}";
                return false;
            }

            // Check the angles: the scalar product of two unit simple bivectors is the
            // product of the cosines of the principal angles between their planes
            if (b1.IsSimple() && b2.IsSimple())
            {
                var expectedCosine =
                    b1.E12 * b2.E12 + b1.E13 * b2.E13 + b1.E14 * b2.E14 +
                    b1.E23 * b2.E23 + b1.E24 * b2.E24 + b1.E34 * b2.E34;

                var cosine = Math.Cos(R1.Angle) * Math.Cos(R2.Angle);

                if (Math.Abs(cosine - expectedCosine) > 1e-8)
                {
                    msg = $"Rotation angles mismatch: expected cosine {expectedCosine}, got {cosine}";
                    return false;
                }
            }

            msg = "Validation passed.";
            return true;
        }
    }
}