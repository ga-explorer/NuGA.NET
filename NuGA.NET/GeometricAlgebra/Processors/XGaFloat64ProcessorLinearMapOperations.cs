using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.LinearMaps;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.GeometricAlgebra.LinearMaps.Versors;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Processors
{
    public partial class XGaFloat64Processor
    {
        /// <summary>
        /// Computes the unilinear map.
        /// </summary>
        /// <param name="basisMapFunc">The basis map func.</param>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap UnilinearMap(Func<IndexSet, XGaFloat64Multivector> basisMapFunc)
        {
            return new XGaFloat64ComputedUnilinearMap(this, basisMapFunc);
        }


        /// <summary>
        /// Computes the identity versor.
        /// </summary>
        /// <returns>The resulting pure versors sequence.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureVersorsSequence IdentityVersor()
        {
            return XGaFloat64PureVersorsSequence.CreateIdentity(this);
        }

        
        /// <summary>
        /// Computes the linear map outermorphism from columns.
        /// </summary>
        /// <param name="array">The array.</param>
        /// <returns>The resulting linear map outermorphism.</returns>
        public XGaFloat64LinearMapOutermorphism LinearMapOutermorphismFromColumns(Matrix<double> array)
        {
            var vectorsCount = array.ColumnCount;

            var basisVectorImagesDictionary = 
                new Dictionary<int, LinFloat64Vector>();

            for (var i = 0; i < vectorsCount; i++)
            {
                var vector = array.Column(i);

                if (!vector.IsZero())
                    basisVectorImagesDictionary.Add(i, vector.ToVectorNd());
            }

            return basisVectorImagesDictionary
                .ToLinUnilinearMap()
                .ToOutermorphism(this);
        }
        
        /// <summary>
        /// Computes the clarke rotation outermorphism.
        /// </summary>
        /// <param name="vectorsCount">The vectors count.</param>
        /// <returns>The resulting linear map outermorphism.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64LinearMapOutermorphism ClarkeRotationOutermorphism(int vectorsCount)
        {
            return LinearMapOutermorphismFromColumns(
                MathNetNumericsMatrixStructureUtils.ClarkeRotationMatrix(vectorsCount)
            );

            //var clarkeMapArray =
            //    Float64ArrayUtils.CreateClarkeRotationArray(vectorsCount);

            //var basisVectorImagesDictionary = 
            //    new Dictionary<int, LinFloat64Vector>();

            //for (var i = 0; i < vectorsCount; i++)
            //    basisVectorImagesDictionary.Add(
            //        i, 
            //        clarkeMapArray.ColumnToLinVector(i)
            //    );

            //return basisVectorImagesDictionary
            //    .ToLinUnilinearMap()
            //    .ToOutermorphism(this);
        }


        /// <summary>
        /// Converts this object to an outermorphism.
        /// </summary>
        /// <param name="linearMap">The linear map.</param>
        /// <returns>The outermorphism.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64LinearMapOutermorphism ToOutermorphism(LinFloat64UnilinearMap linearMap)
        {
            return new XGaFloat64LinearMapOutermorphism(this, linearMap);
        }
        

        /// <summary>
        /// Gets the final mapping array.
        /// </summary>
        /// <param name="omSeq">The outermorphism seq.</param>
        /// <param name="rowsCount">The rows count.</param>
        /// <returns>The final mapping array.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> GetFinalMappingArray(IEnumerable<IXGaFloat64Outermorphism> omSeq, int rowsCount)
        {
            return omSeq.OmMap(
                CreateFreeFrameOfBasis(rowsCount)
            ).GetMatrix(rowsCount);
        }
        

        /// <summary>
        /// Computes the complex eigen pair to pure rotor.
        /// </summary>
        /// <param name="realValue">The real value.</param>
        /// <param name="imagValue">The imag value.</param>
        /// <param name="realVector">The real vector.</param>
        /// <param name="imagVector">The imag vector.</param>
        /// <returns>The resulting pure rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor ComplexEigenPairToPureRotor(double realValue, double imagValue, XGaFloat64Vector realVector, XGaFloat64Vector imagVector)
        {
            //var scalar = scalarProcessor.Add(
            //    scalarProcessor.Times(realValue, realValue),
            //    scalarProcessor.Times(imagValue, imagValue)
            //);

            var angle = LinFloat64PolarAngle.FromVector(realValue, imagValue);

            return realVector.Op(imagVector).ToEuclideanPureRotor(angle);

            //Console.WriteLine($"Eigen value real part: {realValue.GetLaTeXDisplayEquation()}");
            //Console.WriteLine();

            //Console.WriteLine($"Eigen value imag part: {imagValue.GetLaTeXDisplayEquation()}");
            //Console.WriteLine();

            //Console.WriteLine($"Eigen value length: {scalar.GetLaTeXDisplayEquation()}");
            //Console.WriteLine();

            //Console.WriteLine($"Eigen value angle: {angle.GetLaTeXDisplayEquation()}");
            //Console.WriteLine();

            //Console.WriteLine("Eigen vector real part:");
            //Console.WriteLine(realVector.TermsToLaTeX().GetLaTeXDisplayEquation());
            //Console.WriteLine();

            //Console.WriteLine("Eigen vector imag part:");
            //Console.WriteLine(imagVector.TermsToLaTeX().GetLaTeXDisplayEquation());
            //Console.WriteLine();

            //Console.WriteLine("Blade:");
            //Console.WriteLine(blade.ToLaTeXEquationsArray("B", @"\mu"));
            //Console.WriteLine();

            //Console.WriteLine("Final rotor:");
            //Console.WriteLine(rotor.ToLaTeXEquationsArray("R", @"\mu"));
            //Console.WriteLine();

            //Console.WriteLine($"Is simple rotor? {rotor.IsSimpleRotor()}");
            //Console.WriteLine();

            //Console.WriteLine();

            //return rotor;
        }


        /// <summary>
        /// Create an identity rotor
        /// </summary>
        /// <returns>The resulting pure rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor IdentityRotor()
        {
            return XGaFloat64PureRotor.Create(
                1d,
                BivectorZero
            );
        }

        /// <summary>
        /// Create an identity rotor
        /// </summary>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor IdentityScalingRotor()
        {
            return XGaFloat64PureScalingRotor.Create(
                1d,
                BivectorZero
            );
        }

        /// <summary>
        /// Create an identity rotor
        /// </summary>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor IdentityScalingRotor(double scalingFactor)
        {
            return XGaFloat64PureScalingRotor.Create(
                scalingFactor,
                BivectorZero
            );
        }


        /// <summary>
        /// Construct a rotor in the e_i-e_j plane with the given angle where i is less than j
        /// See: Computational Methods in Engineering by S.P. Venkateshan and Prasanna Swaminathan
        /// </summary>
        /// <param name="i">The i.</param>
        /// <param name="j">The j.</param>
        /// <param name="rotationAngle">The rotation angle.</param>
        /// <returns>The resulting pure rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor GivensRotor(int i, int j, LinFloat64PolarAngle rotationAngle)
        {
            Debug.Assert(i >= 0 && j != i);

            var (cosHalfAngle, sinHalfAngle) =
                rotationAngle.HalfPolarAngle();

            return XGaFloat64PureRotor.Create(
                cosHalfAngle,
                BivectorTerm(i, j, sinHalfAngle)
            );
        }

        /// <summary>
        /// Construct a scaled rotor in the e_i-e_j plane with the given angle where i is less than j
        /// See: Computational Methods in Engineering by S.P. Venkateshan and Prasanna Swaminathan
        /// </summary>
        /// <param name="i">The i.</param>
        /// <param name="j">The j.</param>
        /// <param name="rotationAngle">The rotation angle.</param>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor GivensScalingRotor(int i, int j, LinFloat64PolarAngle rotationAngle, double scalingFactor)
        {
            Debug.Assert(i >= 0 && j != i);

            var (cosHalfAngle, sinHalfAngle) =
                rotationAngle.HalfPolarAngle();

            var s = scalingFactor.Sqrt();
            var scalarPart = s * cosHalfAngle;
            var bivectorPart = s * BivectorTerm(i, j, sinHalfAngle);

            return XGaFloat64PureScalingRotor.Create(scalarPart, bivectorPart);
        }
        
        /// <summary>
        /// Construct a rotor in the e_i-e_j plane with the given angle where i is less than j
        /// See: Computational Methods in Engineering by S.P. Venkateshan and Prasanna Swaminathan
        /// </summary>
        /// <param name="i">The i.</param>
        /// <param name="j">The j.</param>
        /// <param name="rotationAngle">The rotation angle.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        public XGaFloat64PureScalingRotor GivensScalingRotor(int i, int j, ILinFloat64Angle rotationAngle)
        {
            Debug.Assert(j != i);

            var halfRotationAngle = 0.5 * rotationAngle.RadiansValue;
            var (sinHalfAngle, cosHalfAngle) = halfRotationAngle.SinCos();

            var bivectorPart = BivectorTerm(
                new Pair<int>(i, j),
                i < j ? sinHalfAngle : -sinHalfAngle
            );

            //var bivectorPart = this.CreateBivectorTerm(i, j, sinHalfAngle);

            return XGaFloat64PureScalingRotor.Create(
                cosHalfAngle + bivectorPart,
                cosHalfAngle - bivectorPart
            );
        }

        /// <summary>
        /// Create a scaled pure rotor in 2D Euclidean space directly using its scalar components
        /// </summary>
        /// <param name="r0">The 0th r.</param>
        /// <param name="r12">The r 12.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor PureScalingRotor2D(float r0, float r12)
        {
            return XGaFloat64PureScalingRotor.Create(
                CreateMultivectorComposer()
                    .SetScalarTerm(r0)
                    .SetBivectorTerm(0, 1, r12)
                    .GetMultivector()
            );
        }

        /// <summary>
        /// Create a scaled pure rotor in 3D Euclidean space directly using its scalar components
        /// </summary>
        /// <param name="r0">The 0th r.</param>
        /// <param name="r12">The r 12.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor PureScalingRotor2D(double r0, double r12)
        {
            return XGaFloat64PureScalingRotor.Create(
                CreateMultivectorComposer()
                    .SetScalarTerm(r0)
                    .SetBivectorTerm(0, 1, r12)
                    .GetMultivector()
            );
        }

        /// <summary>
        /// Create a scaled pure rotor in 3D Euclidean space directly using its scalar components
        /// </summary>
        /// <param name="r0">The 0th r.</param>
        /// <param name="r12">The r 12.</param>
        /// <param name="r13">The r 13.</param>
        /// <param name="r23">The r 23.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor PureScalingRotor3D(float r0, float r12, float r13, float r23)
        {
            return XGaFloat64PureScalingRotor.Create(
                CreateMultivectorComposer()
                    .SetScalarTerm(r0)
                    .SetBivectorTerm(0, 1, r12)
                    .SetBivectorTerm(0, 2, r13)
                    .SetBivectorTerm(1, 2, r23)
                    .GetMultivector()
            );
        }

        /// <summary>
        /// Create a scaled pure rotor in 3D Euclidean space directly using its scalar components
        /// </summary>
        /// <param name="r0">The 0th r.</param>
        /// <param name="r12">The r 12.</param>
        /// <param name="r13">The r 13.</param>
        /// <param name="r23">The r 23.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor PureScalingRotor3D(double r0, double r12, double r13, double r23)
        {
            return XGaFloat64PureScalingRotor.Create(
                CreateMultivectorComposer()
                    .SetScalarTerm(r0)
                    .SetBivectorTerm(0, 1, r12)
                    .SetBivectorTerm(0, 2, r13)
                    .SetBivectorTerm(1, 2, r23)
                    .GetMultivector()
            );
        }


        /// <summary>
        /// Computes the Euclidean scaling rotor 2D.
        /// </summary>
        /// <param name="scalar0">The 0th scalar.</param>
        /// <param name="scalar12">The scalar 12.</param>
        /// <returns>The resulting Euclidean scaling rotor 2D.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64EuclideanScalingRotor2D EuclideanScalingRotor2D(double scalar0, double scalar12)
        {
            return XGaFloat64EuclideanScalingRotor2D.Create(
                this,
                scalar0,
                scalar12
            );
        }
        
        /// <summary>
        /// Computes the Euclidean scaling rotor squared 2D.
        /// </summary>
        /// <param name="scalar0">The 0th scalar.</param>
        /// <param name="scalar12">The scalar 12.</param>
        /// <returns>The resulting Euclidean scaling rotor squared 2D.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64EuclideanScalingRotorSquared2D EuclideanScalingRotorSquared2D(double scalar0, double scalar12)
        {
            return XGaFloat64EuclideanScalingRotorSquared2D.Create(this, scalar0, scalar12);
        }
        

        /// <summary>
        /// Create an identity rotor
        /// </summary>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor IdentityPureScalingRotor()
        {
            var multivector =
                Scalar(1);

            return XGaFloat64PureScalingRotor.Create(
                multivector,
                multivector
            );
        }

        /// <summary>
        /// Computes the identity pure scaling rotor.
        /// </summary>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor IdentityPureScalingRotor(double scalingFactor)
        {
            if (scalingFactor <= 0)
                throw new ArgumentOutOfRangeException(nameof(scalingFactor));

            var multivector =
                Scalar(Math.Sqrt(scalingFactor));

            return XGaFloat64PureScalingRotor.Create(
                multivector,
                multivector
            );
        }

        /// <summary>
        /// Create one rotor from the parametric family of pure rotors taking
        /// sourceVector to targetVector in 3D Euclidean space
        /// </summary>
        /// <param name="sourceVector">The vector being mapped.</param>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <param name="angleTheta">The angle theta.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        public XGaFloat64PureScalingRotor EuclideanParametricPureScalingRotor3D(ILinFloat64Vector3D sourceVector, ILinFloat64Vector3D targetVector, ILinFloat64Angle angleTheta)
        {
            //var this = BasisBladeSet.CreateEuclidean(3);

            // Compute inverse of 3D pseudo-scalar = -e123
            var pseudoScalarInverse =
                BasisBlade((IndexSet)7).ToKVector().EVersorInverse();

            // Compute the smallest angle between source and target vectors
            var cosAngle0 =
                sourceVector.VectorDot(targetVector);

            // Define a rotor S with angle theta in the plane orthogonal to targetVector - sourceVector
            var rotorSBlade =
                targetVector.VectorSubtract(sourceVector).ToXGaVector().EGp(pseudoScalarInverse).GetBivectorPart();

            var rotorS =
                rotorSBlade.ToEuclideanPureScalingRotor(angleTheta);

            // Define parametric 2-blade of rotation
            // The actual plane of rotation is made by rotating the plane containing
            // sourceVector and targetVector by angle theta in the plane orthogonal to
            // targetVector - sourceVector using rotor S
            var rotorBlade =
                rotorS.OmMap(targetVector.ToXGaVector().Op(sourceVector.ToXGaVector())).GetBivectorPart();

            // Define parametric angle of rotation
            var rotorAngle =
                (1 + 2 * (cosAngle0 - 1) / (2 - angleTheta.Sin().Square() * (cosAngle0 + 1))).ArcCos().RadiansToPolarAngle();

            // Math.Acos(1 + 2 * (cosAngle0 - 1) / (2 - Math.Pow(Math.Sin(angleTheta), 2) * (cosAngle0 + 1)));

            // Return the final rotor taking v1 into v2
            return rotorBlade.ToEuclideanPureScalingRotor(rotorAngle);
        }

        /// <summary>
        /// Computes the Euclidean parametric pure scaling rotor 3D.
        /// </summary>
        /// <param name="sourceVector">The vector being mapped.</param>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <param name="angleTheta">The angle theta.</param>
        /// <param name="assumeUnitVectors">If true, the input vectors are assumed to have unit norm (no normalization is done).</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor EuclideanParametricPureScalingRotor3D(ILinFloat64Vector3D sourceVector, ILinFloat64Vector3D targetVector, ILinFloat64Angle angleTheta, bool assumeUnitVectors = false)
        {
            if (assumeUnitVectors)
                EuclideanParametricPureScalingRotor3D(sourceVector, targetVector, angleTheta);

            var (sourceVectorUnit, sourceVectorLength) =
                sourceVector.GetUnitL2NormTuple();

            var (targetVectorUnit, targetVectorLength) =
                targetVector.GetUnitL2NormTuple();

            var scalingFactor = targetVectorLength / sourceVectorLength;

            return EuclideanParametricPureScalingRotor3D(sourceVectorUnit, targetVectorUnit, angleTheta)
                .CreatePureScalingRotor(scalingFactor);
        }

        /// <summary>
        /// Computes the Euclidean parametric pure scaling rotor 3D.
        /// </summary>
        /// <param name="sourceVector">The vector being mapped.</param>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <param name="angleTheta">The angle theta.</param>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor EuclideanParametricPureScalingRotor3D(ILinFloat64Vector3D sourceVector, ILinFloat64Vector3D targetVector, ILinFloat64Angle angleTheta, double scalingFactor)
        {
            return EuclideanParametricPureScalingRotor3D(sourceVector, targetVector, angleTheta)
                .CreatePureScalingRotor(scalingFactor);
        }

        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source basis vector
        /// into the target vector
        /// </summary>
        /// <param name="sourceBasisVectorIndex">The source basis vector index.</param>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <param name="assumeUnitVector">The assume unit vector.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        public XGaFloat64PureScalingRotor EuclideanPureScalingRotor(int sourceBasisVectorIndex, XGaFloat64Vector targetVector, bool assumeUnitVector = false)
        {
            var ek = BasisVector(sourceBasisVectorIndex).ToKVector();
            var vk = targetVector.GetTermScalarByIndex(sourceBasisVectorIndex);
            var vk1 = 1 + vk;

            var scalarPart = (vk1 / 2).Sqrt();
            var bivectorPart = (targetVector - vk * ek).Op(ek) / (2 * vk1).Sqrt();

            return XGaFloat64PureScalingRotor.Create(
                scalarPart + bivectorPart,
                scalarPart - bivectorPart
            );
        }

    }
}
