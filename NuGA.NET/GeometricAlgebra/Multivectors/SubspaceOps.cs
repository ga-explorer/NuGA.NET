using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Frames;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.LinearMaps.Reflectors;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.GeometricAlgebra.Subspaces;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors
{
    public abstract partial class XGaFloat64Multivector
    {
        /// <summary>
        /// Projects on.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <param name="useSubspaceInverse">The use subspace inverse.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector ProjectOn(XGaFloat64KVector subspace, bool useSubspaceInverse)
        {
            Debug.Assert(subspace.IsNearBlade());

            var subspaceInverse =
                useSubspaceInverse
                    ? subspace.VersorInverse()
                    : subspace;

            return Lcp(subspaceInverse).Gp(subspace);
        }


        /// <summary>
        /// Reflects on.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector ReflectOn(XGaFloat64KVector subspace)
        {
            Debug.Assert(subspace.IsNearBlade());

            return subspace
                .Gp(this)
                .Gp(subspace.VersorInverse());
        }

        /// <summary>
        /// Reflects the direct on direct.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector ReflectDirectOnDirect(XGaFloat64KVector subspace)
        {
            return GetKVectorParts()
                .Select(kv => kv.ReflectDirectOnDirect(subspace))
                .Aggregate(
                    (XGaFloat64Multivector)Processor.ScalarZero,
                    (a, b) => a.Add(b)
                );
        }

        /// <summary>
        /// Reflects the direct on dual.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector ReflectDirectOnDual(XGaFloat64KVector subspace)
        {
            return GetKVectorParts()
                .Select(kv => kv.ReflectDirectOnDual(subspace))
                .Aggregate(
                    (XGaFloat64Multivector)Processor.ScalarZero,
                    (a, b) => a.Add(b)
                );
        }

        /// <summary>
        /// Reflects the dual on direct.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector ReflectDualOnDirect(XGaFloat64KVector subspace, int vSpaceDimensions)
        {
            return GetKVectorParts()
                .Select(kv => kv.ReflectDualOnDirect(subspace, vSpaceDimensions))
                .Aggregate(
                    (XGaFloat64Multivector)Processor.ScalarZero,
                    (a, b) => a.Add(b)
                );
        }

        /// <summary>
        /// Reflects the dual on dual.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector ReflectDualOnDual(XGaFloat64KVector subspace)
        {
            return GetKVectorParts()
                .Select(kv => kv.ReflectDualOnDual(subspace))
                .Aggregate(
                    (XGaFloat64Multivector)Processor.ScalarZero,
                    (a, b) => a.Add(b)
                );
        }

    }

    public abstract partial class XGaFloat64KVector
    {

        /// <summary>
        /// Converts this object to a subspace.
        /// </summary>
        /// <returns>The subspace.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Subspace ToSubspace()
        {
            return new XGaFloat64Subspace(this);
        }

        /// <summary>
        /// Computes the dual to subspace.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting subspace.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Subspace DualToSubspace(int vSpaceDimensions)
        {
            return new XGaFloat64Subspace(
                Dual(vSpaceDimensions)
            );
        }

        /// <summary>
        /// Computes the un-dual to subspace.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting subspace.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Subspace UnDualToSubspace(int vSpaceDimensions)
        {
            return new XGaFloat64Subspace(
                UnDual(vSpaceDimensions)
            );
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ReflectOn(XGaFloat64KVector subspace)
        {
            Debug.Assert(subspace.IsNearBlade());

            return subspace
                .Gp(this)
                .Gp(subspace.VersorInverse())
                .GetKVectorPart(Grade);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ReflectDirectOnDirect(XGaFloat64KVector subspace)
        {
            var mv1 = ReflectOn(subspace);

            var n = Grade * (subspace.Grade + 1);

            return n.IsOdd() ? -mv1 : mv1;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ReflectDirectOnDual(XGaFloat64KVector subspace)
        {
            var mv1 = ReflectOn(subspace);

            var n = Grade * subspace.Grade;

            return n.IsOdd() ? -mv1 : mv1;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ReflectDualOnDirect(XGaFloat64KVector subspace, int vSpaceDimensions)
        {
            var mv1 = ReflectOn(subspace);

            var n = (Grade + 1) * (subspace.Grade + 1) + vSpaceDimensions - 1;

            return n.IsOdd() ? -mv1 : mv1;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ReflectDualOnDual(XGaFloat64KVector subspace)
        {
            var mv1 = ReflectOn(subspace);

            var n = (Grade + 1) * subspace.Grade;

            return n.IsOdd() ? -mv1 : mv1;
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ProjectOn(XGaFloat64KVector subspace, bool useSubspaceInverse)
        {
            Debug.Assert(subspace.IsNearBlade());

            var subspaceInverse =
                useSubspaceInverse
                    ? subspace.VersorInverse()
                    : subspace;

            return Lcp(subspaceInverse).Gp(subspace).GetKVectorPart(Grade);
        }
        
        
    }

    public sealed partial class XGaFloat64Scalar
    {

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ReflectOn(XGaFloat64KVector subspace)
        {
            Debug.Assert(subspace.IsNearBlade());

            return this;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ReflectDirectOnDirect(XGaFloat64KVector subspace)
        {
            return this;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ReflectDirectOnDual(XGaFloat64KVector subspace)
        {
            return this;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ReflectDualOnDirect(XGaFloat64KVector subspace, int vSpaceDimensions)
        {
            var n = subspace.Grade + vSpaceDimensions;

            return n.IsOdd() ? -this : this;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ReflectDualOnDual(XGaFloat64KVector subspace)
        {
            return subspace.IsOdd() ? -this : this;
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ProjectOn(XGaFloat64KVector subspace, bool useSubspaceInverse)
        {
            Debug.Assert(subspace.IsNearBlade());

            var subspaceInverse =
                useSubspaceInverse
                    ? subspace.VersorInverse()
                    : subspace;

            return Lcp(subspaceInverse).Gp(subspace).GetScalarPart();
        }
    }

    public sealed partial class XGaFloat64Vector
    {

        /// <summary>
        /// Creates the basis vector frame fixed.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The basis vector frame fixed.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64VectorFrameFixed CreateBasisVectorFrameFixed(int vSpaceDimensions)
        {
            return Processor
                .CreateFreeFrameOfBasis(vSpaceDimensions)
                .CreateFixedFrame(this);
        }

        /// <summary>
        /// Creates the fixed frame of scaled basis.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The fixed frame of scaled basis.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64VectorFrameFixed CreateFixedFrameOfScaledBasis(int vSpaceDimensions, double scalingFactor)
        {
            return Processor
                .CreateFreeFrameOfScaledBasis(vSpaceDimensions, scalingFactor)
                .CreateFixedFrame(this);
        }

        /// <summary>
        /// Creates the fixed frame of simplex.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The fixed frame of simplex.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64VectorFrameFixed CreateFixedFrameOfSimplex(int vSpaceDimensions, double scalingFactor)
        {
            return Processor
                .CreateFreeFrameOfSimplex(vSpaceDimensions, scalingFactor)
                .CreateFixedFrame(this);
        }


        /// <summary>
        /// Projects on vector.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector ProjectOnVector(XGaFloat64Vector subspace)
        {
            return ProjectOn(subspace.ToSubspace());
        }

        /// <summary>
        /// Projects on bivector.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector ProjectOnBivector(XGaFloat64Bivector subspace)
        {
            return ProjectOn(subspace.ToSubspace());
        }

        /// <summary>
        /// Projects on k-vector.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector ProjectOnKVector(XGaFloat64KVector subspace)
        {
            return ProjectOn(subspace.ToSubspace());
        }

        /// <summary>
        /// Projects on.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector ProjectOn(XGaFloat64Subspace subspace)
        {
            return subspace.Project(this);
        }

        /// <summary>
        /// Computes the reject on vector.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector RejectOnVector(XGaFloat64Vector subspace)
        {
            return this - ProjectOn(subspace.ToSubspace());
        }

        /// <summary>
        /// Computes the reject on bivector.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector RejectOnBivector(XGaFloat64Bivector subspace)
        {
            return this - ProjectOn(subspace.ToSubspace());
        }

        /// <summary>
        /// Computes the reject on k-vector.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector RejectOnKVector(XGaFloat64KVector subspace)
        {
            return this - ProjectOn(subspace.ToSubspace());
        }

        /// <summary>
        /// Computes the reject on.
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector RejectOn(XGaFloat64Subspace subspace)
        {
            return this - subspace.Project(this);
        }


        /// <summary>
        /// Applies the Gram-Schmidt process.
        /// </summary>
        /// <param name="v2">The second (right) operand.</param>
        /// <param name="makeUnitVectors">If true, the resulting vectors are normalized to unit length.</param>
        /// <returns>The resulting pair.</returns>
        public Pair<XGaFloat64Vector> ApplyGramSchmidt(XGaFloat64Vector v2, bool makeUnitVectors)
        {
            var vectorsList = new[] { this, v2 }.ApplyGramSchmidt(
                makeUnitVectors
            );

            var zeroVector = Processor.VectorZero;

            return vectorsList.Count switch
            {
                0 => new Pair<XGaFloat64Vector>(zeroVector, zeroVector),
                1 => new Pair<XGaFloat64Vector>(vectorsList[0], zeroVector),
                _ => new Pair<XGaFloat64Vector>(vectorsList[0], vectorsList[1])
            };
        }

        /// <summary>
        /// Applies the Gram-Schmidt process.
        /// </summary>
        /// <param name="v2">The second (right) operand.</param>
        /// <param name="v3">The third v.</param>
        /// <param name="makeUnitVectors">If true, the resulting vectors are normalized to unit length.</param>
        /// <returns>The resulting triplet.</returns>
        public Triplet<XGaFloat64Vector> ApplyGramSchmidt(XGaFloat64Vector v2, XGaFloat64Vector v3, bool makeUnitVectors)
        {
            var vectorsList = new[] { this, v2, v3 }.ApplyGramSchmidt(
                makeUnitVectors
            );

            var zeroVector = Processor.VectorZero;

            return vectorsList.Count switch
            {
                0 => new Triplet<XGaFloat64Vector>(zeroVector, zeroVector, zeroVector),
                1 => new Triplet<XGaFloat64Vector>(vectorsList[0], zeroVector, zeroVector),
                2 => new Triplet<XGaFloat64Vector>(vectorsList[0], vectorsList[1], zeroVector),
                _ => new Triplet<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2])
            };
        }

        /// <summary>
        /// Applies the Gram-Schmidt process.
        /// </summary>
        /// <param name="v2">The second (right) operand.</param>
        /// <param name="v3">The third v.</param>
        /// <param name="v4">The fourth v.</param>
        /// <param name="makeUnitVectors">If true, the resulting vectors are normalized to unit length.</param>
        /// <returns>The resulting quad.</returns>
        public Quad<XGaFloat64Vector> ApplyGramSchmidt(XGaFloat64Vector v2, XGaFloat64Vector v3, XGaFloat64Vector v4, bool makeUnitVectors)
        {
            var vectorsList = new[] { this, v2, v3, v4 }.ApplyGramSchmidt(
                makeUnitVectors
            );

            var zeroVector = Processor.VectorZero;

            return vectorsList.Count switch
            {
                0 => new Quad<XGaFloat64Vector>(zeroVector, zeroVector, zeroVector, zeroVector),
                1 => new Quad<XGaFloat64Vector>(vectorsList[0], zeroVector, zeroVector, zeroVector),
                2 => new Quad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], zeroVector, zeroVector),
                3 => new Quad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], zeroVector),
                _ => new Quad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3])
            };
        }

        /// <summary>
        /// Applies the Gram-Schmidt process.
        /// </summary>
        /// <param name="v2">The second (right) operand.</param>
        /// <param name="v3">The third v.</param>
        /// <param name="v4">The fourth v.</param>
        /// <param name="v5">The 5th v.</param>
        /// <param name="makeUnitVectors">If true, the resulting vectors are normalized to unit length.</param>
        /// <returns>The resulting quint.</returns>
        public Quint<XGaFloat64Vector> ApplyGramSchmidt(XGaFloat64Vector v2, XGaFloat64Vector v3, XGaFloat64Vector v4, XGaFloat64Vector v5, bool makeUnitVectors)
        {
            var vectorsList = new[] { this, v2, v3, v4, v5 }.ApplyGramSchmidt(
                makeUnitVectors
            );

            var zeroVector = Processor.VectorZero;

            return vectorsList.Count switch
            {
                0 => new Quint<XGaFloat64Vector>(zeroVector, zeroVector, zeroVector, zeroVector, zeroVector),
                1 => new Quint<XGaFloat64Vector>(vectorsList[0], zeroVector, zeroVector, zeroVector, zeroVector),
                2 => new Quint<XGaFloat64Vector>(vectorsList[0], vectorsList[1], zeroVector, zeroVector, zeroVector),
                3 => new Quint<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], zeroVector, zeroVector),
                4 => new Quint<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3], zeroVector),
                _ => new Quint<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3], vectorsList[4])
            };
        }

        /// <summary>
        /// Applies the Gram-Schmidt process.
        /// </summary>
        /// <param name="v2">The second (right) operand.</param>
        /// <param name="v3">The third v.</param>
        /// <param name="v4">The fourth v.</param>
        /// <param name="v5">The 5th v.</param>
        /// <param name="v6">The 6th v.</param>
        /// <param name="makeUnitVectors">If true, the resulting vectors are normalized to unit length.</param>
        /// <returns>The resulting hexad.</returns>
        public Hexad<XGaFloat64Vector> ApplyGramSchmidt(XGaFloat64Vector v2, XGaFloat64Vector v3, XGaFloat64Vector v4, XGaFloat64Vector v5, XGaFloat64Vector v6, bool makeUnitVectors)
        {
            var vectorsList = new[] { this, v2, v3, v4, v5, v6 }.ApplyGramSchmidt(
                makeUnitVectors
            );

            var zeroVector = Processor.VectorZero;

            return vectorsList.Count switch
            {
                0 => new Hexad<XGaFloat64Vector>(zeroVector, zeroVector, zeroVector, zeroVector, zeroVector, zeroVector),
                1 => new Hexad<XGaFloat64Vector>(vectorsList[0], zeroVector, zeroVector, zeroVector, zeroVector, zeroVector),
                2 => new Hexad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], zeroVector, zeroVector, zeroVector, zeroVector),
                3 => new Hexad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], zeroVector, zeroVector, zeroVector),
                4 => new Hexad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3], zeroVector, zeroVector),
                5 => new Hexad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3], vectorsList[4], zeroVector),
                _ => new Hexad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3], vectorsList[4], vectorsList[5])
            };
        }

        /// <summary>
        /// Applies the Gram-Schmidt process by projections.
        /// </summary>
        /// <param name="v2">The second (right) operand.</param>
        /// <param name="makeUnitVectors">If true, the resulting vectors are normalized to unit length.</param>
        /// <returns>The resulting pair.</returns>
        public Pair<XGaFloat64Vector> ApplyGramSchmidtByProjections(XGaFloat64Vector v2, bool makeUnitVectors)
        {
            var vectorsList = new[] { this, v2 }.ApplyGramSchmidtByProjections(
                makeUnitVectors
            );

            var zeroVector = Processor.VectorZero;

            return vectorsList.Count switch
            {
                0 => new Pair<XGaFloat64Vector>(zeroVector, zeroVector),
                1 => new Pair<XGaFloat64Vector>(vectorsList[0], zeroVector),
                _ => new Pair<XGaFloat64Vector>(vectorsList[0], vectorsList[1])
            };
        }

        /// <summary>
        /// Applies the Gram-Schmidt process by projections.
        /// </summary>
        /// <param name="v2">The second (right) operand.</param>
        /// <param name="v3">The third v.</param>
        /// <param name="makeUnitVectors">If true, the resulting vectors are normalized to unit length.</param>
        /// <returns>The resulting triplet.</returns>
        public Triplet<XGaFloat64Vector> ApplyGramSchmidtByProjections(XGaFloat64Vector v2, XGaFloat64Vector v3, bool makeUnitVectors)
        {
            var vectorsList = new[] { this, v2, v3 }.ApplyGramSchmidtByProjections(
                makeUnitVectors
            );

            var zeroVector = Processor.VectorZero;

            return vectorsList.Count switch
            {
                0 => new Triplet<XGaFloat64Vector>(zeroVector, zeroVector, zeroVector),
                1 => new Triplet<XGaFloat64Vector>(vectorsList[0], zeroVector, zeroVector),
                2 => new Triplet<XGaFloat64Vector>(vectorsList[0], vectorsList[1], zeroVector),
                _ => new Triplet<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2])
            };
        }

        /// <summary>
        /// Applies the Gram-Schmidt process by projections.
        /// </summary>
        /// <param name="v2">The second (right) operand.</param>
        /// <param name="v3">The third v.</param>
        /// <param name="v4">The fourth v.</param>
        /// <param name="makeUnitVectors">If true, the resulting vectors are normalized to unit length.</param>
        /// <returns>The resulting quad.</returns>
        public Quad<XGaFloat64Vector> ApplyGramSchmidtByProjections(XGaFloat64Vector v2, XGaFloat64Vector v3, XGaFloat64Vector v4, bool makeUnitVectors)
        {
            var vectorsList = new[] { this, v2, v3, v4 }.ApplyGramSchmidtByProjections(
                makeUnitVectors
            );

            var zeroVector = Processor.VectorZero;

            return vectorsList.Count switch
            {
                0 => new Quad<XGaFloat64Vector>(zeroVector, zeroVector, zeroVector, zeroVector),
                1 => new Quad<XGaFloat64Vector>(vectorsList[0], zeroVector, zeroVector, zeroVector),
                2 => new Quad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], zeroVector, zeroVector),
                3 => new Quad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], zeroVector),
                _ => new Quad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3])
            };
        }

        /// <summary>
        /// Applies the Gram-Schmidt process by projections.
        /// </summary>
        /// <param name="v2">The second (right) operand.</param>
        /// <param name="v3">The third v.</param>
        /// <param name="v4">The fourth v.</param>
        /// <param name="v5">The 5th v.</param>
        /// <param name="makeUnitVectors">If true, the resulting vectors are normalized to unit length.</param>
        /// <returns>The resulting quint.</returns>
        public Quint<XGaFloat64Vector> ApplyGramSchmidtByProjections(XGaFloat64Vector v2, XGaFloat64Vector v3, XGaFloat64Vector v4, XGaFloat64Vector v5, bool makeUnitVectors)
        {
            var vectorsList = new[] { this, v2, v3, v4, v5 }.ApplyGramSchmidtByProjections(
                makeUnitVectors
            );

            var zeroVector = Processor.VectorZero;

            return vectorsList.Count switch
            {
                0 => new Quint<XGaFloat64Vector>(zeroVector, zeroVector, zeroVector, zeroVector, zeroVector),
                1 => new Quint<XGaFloat64Vector>(vectorsList[0], zeroVector, zeroVector, zeroVector, zeroVector),
                2 => new Quint<XGaFloat64Vector>(vectorsList[0], vectorsList[1], zeroVector, zeroVector, zeroVector),
                3 => new Quint<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], zeroVector, zeroVector),
                4 => new Quint<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3], zeroVector),
                _ => new Quint<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3], vectorsList[4])
            };
        }

        /// <summary>
        /// Applies the Gram-Schmidt process by projections.
        /// </summary>
        /// <param name="v2">The second (right) operand.</param>
        /// <param name="v3">The third v.</param>
        /// <param name="v4">The fourth v.</param>
        /// <param name="v5">The 5th v.</param>
        /// <param name="v6">The 6th v.</param>
        /// <param name="makeUnitVectors">If true, the resulting vectors are normalized to unit length.</param>
        /// <returns>The resulting hexad.</returns>
        public Hexad<XGaFloat64Vector> ApplyGramSchmidtByProjections(XGaFloat64Vector v2, XGaFloat64Vector v3, XGaFloat64Vector v4, XGaFloat64Vector v5, XGaFloat64Vector v6, bool makeUnitVectors)
        {
            var vectorsList = new[] { this, v2, v3, v4, v5, v6 }.ApplyGramSchmidtByProjections(
                makeUnitVectors
            );

            var zeroVector = Processor.VectorZero;

            return vectorsList.Count switch
            {
                0 => new Hexad<XGaFloat64Vector>(zeroVector, zeroVector, zeroVector, zeroVector, zeroVector, zeroVector),
                1 => new Hexad<XGaFloat64Vector>(vectorsList[0], zeroVector, zeroVector, zeroVector, zeroVector, zeroVector),
                2 => new Hexad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], zeroVector, zeroVector, zeroVector, zeroVector),
                3 => new Hexad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], zeroVector, zeroVector, zeroVector),
                4 => new Hexad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3], zeroVector, zeroVector),
                5 => new Hexad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3], vectorsList[4], zeroVector),
                _ => new Hexad<XGaFloat64Vector>(vectorsList[0], vectorsList[1], vectorsList[2], vectorsList[3], vectorsList[4], vectorsList[5])
            };
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector ReflectOn(XGaFloat64KVector subspace)
        {
            Debug.Assert(subspace.IsNearBlade());

            return subspace
                .Gp(this)
                .Gp(subspace.VersorInverse())
                .GetVectorPart();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector ReflectDirectOnDirect(XGaFloat64KVector subspace)
        {
            var mv1 = ReflectOn(subspace);

            return subspace.IsEven() ? -mv1 : mv1;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector ReflectDirectOnDual(XGaFloat64KVector subspace)
        {
            var mv1 = ReflectOn(subspace);

            return subspace.IsOdd() ? -mv1 : mv1;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector ReflectDualOnDirect(XGaFloat64KVector subspace, int vSpaceDimensions)
        {
            var mv1 = ReflectOn(subspace);

            var n = vSpaceDimensions - 1;

            return n.IsOdd() ? -mv1 : mv1;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector ReflectDualOnDual(XGaFloat64KVector subspace)
        {
            return ReflectOn(subspace);
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector ProjectOn(XGaFloat64KVector subspace, bool useSubspaceInverse)
        {
            Debug.Assert(subspace.IsNearBlade());

            var subspaceInverse =
                useSubspaceInverse
                    ? subspace.VersorInverse()
                    : subspace;

            return Lcp(subspaceInverse).Gp(subspace).GetVectorPart();
        }



        /// <summary>
        /// Gets the normal vector.
        /// </summary>
        /// <returns>The normal vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector GetNormalVector()
        {
            return ToLinVector().GetUnitNormal().ToXGaVector(Processor);
        }

        /// <summary>
        /// Gets a non-null vector with at most two terms that is normal to this vector under
        /// a diagonal metric.
        /// </summary>
        /// <param name="getSignature">The signature of each basis vector.</param>
        /// <returns>The normal vector, not normalized.</returns>
        private XGaFloat64Vector GetNormalVector(Func<int, int> getSignature)
        {
            // A non-null basis vector not used by this vector is normal to it
            for (var k = 0; k < VSpaceDimensions; k++)
                if (this[k] == 0d && getSignature(k) != 0)
                    return Processor.VectorTerm(k);

            // The vector (-s_j v_j) e_i + (s_i v_i) e_j is normal to this vector. Only a
            // sign and a swap are involved, so there is no loss of accuracy. Take i as the
            // largest term, and j as the term that leads farthest from the null vectors
            var i = Ids.MaxBy(id => Math.Abs(getSignature(id.FirstIndex) * this[id.FirstIndex])).FirstIndex;

            var maxQuality = Float64Utils.DefaultTolerance;
            XGaFloat64Vector normal = null;

            for (var j = 0; j < VSpaceDimensions; j++)
            {
                if (j == i) continue;

                var x = -getSignature(j) * this[j];
                var y = getSignature(i) * this[i];

                var scale = Math.Max(Math.Abs(x), Math.Abs(y));
                if (scale == 0d) continue;

                x /= scale;
                y /= scale;

                var quality = Math.Abs(getSignature(i) * x * x + getSignature(j) * y * y) / (x * x + y * y);

                if (quality <= maxQuality) continue;

                maxQuality = quality;
                normal = Processor.VectorTerm(i, x) + Processor.VectorTerm(j, y);
            }

            if (normal is not null) return normal;

            // Use the first non-null basis vector outside this vector
            var index = VSpaceDimensions;
            while (getSignature(index) == 0) index++;

            return Processor.VectorTerm(index);
        }

        /// <summary>
        /// Gets the unit normal vector.
        /// </summary>
        /// <returns>The unit normal vector.</returns>
        public XGaFloat64Vector GetUnitNormalVector()
        {
            var normal = GetNormalVector(index => Processor.Signature(index).Value);

            return normal.Divide(normal.Magnitude());
        }

        /// <summary>
        /// Gets the e unit normal vector.
        /// </summary>
        /// <returns>The e unit normal vector.</returns>
        public XGaFloat64Vector GetEUnitNormalVector()
        {
            return GetNormalVector(_ => 1).DivideByEMagnitude();
        }


        /// <summary>
        /// Gets the Euclidean angle.
        /// </summary>
        /// <param name="vector2">The second vector.</param>
        /// <param name="assumeUnitVectors">If true, the input vectors are assumed to have unit norm (no normalization is done).</param>
        /// <returns>The Euclidean angle.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public ILinFloat64Angle GetEuclideanAngle(XGaFloat64Vector vector2, bool assumeUnitVectors = false)
        {
            var u = assumeUnitVectors ? this : DivideByEMagnitude();
            var v = assumeUnitVectors ? vector2 : vector2.DivideByEMagnitude();

            // The half angle satisfies tan(angle / 2) = |u - v| / |u + v| for vectors of equal
            // length. Unlike the arc-cosine, it is accurate near 0 and near 180 degrees
            var halfSin = (u - v).EMagnitude();
            var halfCos = (u + v).EMagnitude();

            return (2d * Math.Atan2(halfSin, halfCos)).RadiansToPolarAngle();
        }

        /// <summary>
        /// Gets the unit bisector.
        /// </summary>
        /// <param name="vector2">The second vector.</param>
        /// <param name="assumeEqualNormVectors">The assume equal norm vectors.</param>
        /// <returns>The unit bisector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector GetUnitBisector(XGaFloat64Vector vector2, bool assumeEqualNormVectors = false)
        {
            var v = assumeEqualNormVectors
                ? this + vector2
                : DivideByEMagnitude() + vector2.DivideByEMagnitude();

            return v.DivideByEMagnitude();
        }


        /// <summary>
        /// Computes the outermorphism map using.
        /// </summary>
        /// <param name="om">The outermorphism.</param>
        /// <returns>The resulting vector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Vector OmMapUsing(IXGaFloat64Outermorphism om)
        {
            return om.OmMap(this);
        }


        /// <summary>
        /// Gets the Euclidean rotor from basis.
        /// </summary>
        /// <param name="index">The zero-based index of the basis vector.</param>
        /// <returns>The Euclidean rotor from basis.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor GetEuclideanRotorFromBasis(int index)
        {
            return Processor
                .VectorTerm(index)
                .CreatePureRotor(this);
        }

        /// <summary>
        /// Gets the Euclidean rotor from.
        /// </summary>
        /// <param name="vector1">The first vector.</param>
        /// <returns>The Euclidean rotor from.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor GetEuclideanRotorFrom(XGaFloat64Vector vector1)
        {
            return vector1.CreatePureRotor(this);
        }

        /// <summary>
        /// Gets the Euclidean rotor from.
        /// </summary>
        /// <param name="vector1">The first vector.</param>
        /// <param name="assumeUnitVectors">If true, the input vectors are assumed to have unit norm (no normalization is done).</param>
        /// <returns>The Euclidean rotor from.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor GetEuclideanRotorFrom(XGaFloat64Vector vector1, bool assumeUnitVectors)
        {
            return vector1.CreatePureRotor(
                this,
                assumeUnitVectors
            );
        }


        /// <summary>
        /// Gets the Euclidean rotor to basis.
        /// </summary>
        /// <param name="index">The zero-based index of the basis vector.</param>
        /// <returns>The Euclidean rotor to basis.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor GetEuclideanRotorToBasis(int index)
        {
            return CreatePureRotor(
                Processor.VectorTerm(index)
            );
        }

        /// <summary>
        /// Gets the Euclidean rotor to.
        /// </summary>
        /// <param name="vector2">The second vector.</param>
        /// <returns>The Euclidean rotor to.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor GetEuclideanRotorTo(XGaFloat64Vector vector2)
        {
            return CreatePureRotor(vector2);
        }

        /// <summary>
        /// Gets the Euclidean rotor to.
        /// </summary>
        /// <param name="vector2">The second vector.</param>
        /// <param name="assumeUnitVectors">If true, the input vectors are assumed to have unit norm (no normalization is done).</param>
        /// <returns>The Euclidean rotor to.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor GetEuclideanRotorTo(XGaFloat64Vector vector2, bool assumeUnitVectors)
        {
            return CreatePureRotor(
                vector2,
                assumeUnitVectors
            );
        }

        /// <summary>
        /// Find a Euclidean rotor from vector1 to its projection on subspace
        /// </summary>
        /// <param name="subspace">The subspace.</param>
        /// <returns>The Euclidean rotor to.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor GetEuclideanRotorTo(XGaFloat64Subspace subspace)
        {
            return CreatePureRotor(
                subspace.Project(this)
            );
        }


        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source vector into the target vector
        /// </summary>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <param name="assumeUnitVectors">If true, the input vectors are assumed to have unit norm (no normalization is done).</param>
        /// <returns>The pure rotor.</returns>
        public XGaFloat64PureRotor CreatePureRotor(XGaFloat64Vector targetVector, bool assumeUnitVectors = false)
        {
            var (cosHalfAngle, sinHalfAngle, unitPlane) =
                XGaFloat64RotorUtils.GetEuclideanRotationHalfAngleAndPlane(this, targetVector);

            return sinHalfAngle == 0
                ? Processor.IdentityRotor()
                : XGaFloat64PureRotor.Create(
                    cosHalfAngle,
                    unitPlane.Times(sinHalfAngle)
                );
        }

        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source vector
        /// into the target vector
        /// </summary>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <returns>The pure scaling rotor.</returns>
        public XGaFloat64PureScalingRotor CreatePureScalingRotor(XGaFloat64Vector targetVector)
        {
            var scalingFactor = (targetVector.EMagnitude() / EMagnitude()).Sqrt();

            var (cosHalfAngle, sinHalfAngle, unitPlane) =
                XGaFloat64RotorUtils.GetEuclideanRotationHalfAngleAndPlane(this, targetVector);

            if (sinHalfAngle == 0)
                return XGaFloat64PureScalingRotor.Create(Processor, scalingFactor);

            return XGaFloat64PureScalingRotor.Create(
                scalingFactor * cosHalfAngle,
                unitPlane.Times(scalingFactor * sinHalfAngle)
            );
        }

        /// <summary>
        /// Create one rotor from the parametric family of pure rotors taking
        /// this to targetVector in 3D Euclidean space
        /// </summary>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <param name="angleTheta">The angle theta.</param>
        /// <returns>The parametric pure rotor 3D.</returns>
        public XGaFloat64PureRotor CreateParametricPureRotor3D(XGaFloat64Vector targetVector, LinFloat64PolarAngle angleTheta)
        {
            var u = DivideByEMagnitude();

            // The shortest rotation is by the angle 2 h in the plane normal ^ u
            var (halfCos, halfSin, unitPlane) =
                XGaFloat64RotorUtils.GetEuclideanRotationHalfAngleAndPlane(u, targetVector);

            if (halfSin == 0d)
                return Processor.IdentityRotor();

            // The unit vector in the direction of v - u is made from the plane and the half angle, not
            // by subtracting the vectors, so that it stays in the plane for nearly parallel vectors
            var normal = unitPlane.ERcp(u);
            var direction = normal.Times(halfCos) - u.Times(halfSin);

            // Define a rotor S with angle theta in the plane orthogonal to v - u
            var rotorS =
                direction
                    .EGp(Processor.PseudoScalarInverse(3))
                    .GetBivectorPart()
                    .ToEuclideanPureRotor(angleTheta);

            // Define the parametric 2-blade of rotation. The actual plane of rotation is made
            // by rotating the plane containing the two vectors by angle theta in the plane
            // orthogonal to v - u using rotor S
            var rotorBlade = rotorS.OmMap(unitPlane);

            // The parametric angle of rotation satisfies
            //    tan(rotorAngle / 2) = tan(angle / 2) / cos(theta)
            // For cos(theta) < 0 the plane of rotation is reversed, and the rotation takes the
            // long way around, which the signs given to atan2 take into account
            var rotorHalfAngle =
                Math.Atan2(halfSin, halfCos * angleTheta.CosValue);

            return XGaFloat64PureRotor.Create(
                Math.Cos(rotorHalfAngle),
                rotorBlade.Times(Math.Sin(rotorHalfAngle) / rotorBlade.EMagnitude())
            );
        }

        /// <summary>
        /// Creates the scaled parametric pure rotor 3D.
        /// </summary>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <param name="angleTheta">The angle theta.</param>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The scaled parametric pure rotor 3D.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor CreateScaledParametricPureRotor3D(XGaFloat64Vector targetVector, LinFloat64PolarAngle angleTheta, double scalingFactor)
        {
            return CreateParametricPureRotor3D(targetVector, angleTheta)
                .CreatePureScalingRotor(scalingFactor);
        }


        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source basis vector
        /// into the target vector
        /// </summary>
        /// <param name="sourceAxis">The source axis.</param>
        /// <param name="assumeUnitVector">The assume unit vector.</param>
        /// <returns>The pure scaling rotor from axis.</returns>
        public XGaFloat64PureScalingRotor CreatePureScalingRotorFromAxis(LinBasisVector sourceAxis, bool assumeUnitVector = false)
        {
            return XGaFloat64RotorUtils.CreateEuclideanPureScalingRotor(
                Processor.AxisVector(sourceAxis),
                this,
                assumeUnitVector ? 1d : EMagnitude()
            );
        }

        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source basis vector
        /// into the target vector
        /// </summary>
        /// <param name="targetAxis">The target axis.</param>
        /// <param name="assumeUnitVector">The assume unit vector.</param>
        /// <returns>The pure scaling rotor to axis.</returns>
        public XGaFloat64PureScalingRotor CreatePureScalingRotorToAxis(LinBasisVector targetAxis, bool assumeUnitVector = false)
        {
            return XGaFloat64RotorUtils.CreateEuclideanPureScalingRotor(
                this,
                Processor.AxisVector(targetAxis),
                assumeUnitVector ? 1d : 1d / EMagnitude()
            );
        }

        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source basis vector
        /// into the target vector
        /// </summary>
        /// <param name="sourceAxis">The source axis.</param>
        /// <param name="assumeUnitVector">The assume unit vector.</param>
        /// <returns>The pure rotor from axis.</returns>
        public XGaFloat64PureRotor CreatePureRotorFromAxis(LinBasisVector sourceAxis, bool assumeUnitVector = false)
        {
            return Processor.AxisVector(sourceAxis).CreatePureRotor(this, assumeUnitVector);
        }

        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source vector
        /// into the target basis vector
        /// </summary>
        /// <param name="targetAxis">The target axis.</param>
        /// <param name="assumeUnitVector">The assume unit vector.</param>
        /// <returns>The pure rotor to axis.</returns>
        public XGaFloat64PureRotor CreatePureRotorToAxis(LinBasisVector targetAxis, bool assumeUnitVector = false)
        {
            return CreatePureRotor(Processor.AxisVector(targetAxis), assumeUnitVector);
        }

        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source vector
        /// into the target basis vector
        /// </summary>
        /// <param name="targetAxis">The target axis.</param>
        /// <param name="assumeUnitVector">The assume unit vector.</param>
        /// <returns>The pure rotor.</returns>
        public XGaFloat64PureRotor CreatePureRotor(LinBasisVector targetAxis, bool assumeUnitVector = false)
        {
            return CreatePureRotor(Processor.AxisVector(targetAxis), assumeUnitVector);
        }

        /// <summary>
        /// Creates the pure rotor sequence.
        /// </summary>
        /// <param name="sourceVector2">The second source vector.</param>
        /// <param name="targetVector1">The first target vector.</param>
        /// <param name="targetVector2">The second target vector.</param>
        /// <param name="assumeUnitVectors">If true, the input vectors are assumed to have unit norm (no normalization is done).</param>
        /// <returns>The pure rotor sequence.</returns>
        public XGaFloat64PureRotorSequence CreatePureRotorSequence(XGaFloat64Vector sourceVector2, XGaFloat64Vector targetVector1, XGaFloat64Vector targetVector2, bool assumeUnitVectors = false)
        {
            var (rotor1, rotor2) =
                XGaFloat64RotorUtils.GetEuclideanVectorPairRotors(
                    this,
                    sourceVector2,
                    targetVector1,
                    targetVector2
                );

            return XGaFloat64PureRotorSequence.Create(rotor1, rotor2);
        }

        /// <summary>
        /// Creates the pure rotor.
        /// </summary>
        /// <param name="inputVector2">The second input vector.</param>
        /// <param name="rotatedVector1">The first rotated vector.</param>
        /// <param name="rotatedVector2">The second rotated vector.</param>
        /// <param name="baseSpaceDimensions">The base space dimensions.</param>
        /// <returns>The pure rotor.</returns>
        public XGaFloat64PureRotor CreatePureRotor(XGaFloat64Vector inputVector2, XGaFloat64Vector rotatedVector1, XGaFloat64Vector rotatedVector2, int baseSpaceDimensions)
        {
            var (rotor1, rotor2) =
                XGaFloat64RotorUtils.GetEuclideanVectorPairRotors(
                    this,
                    inputVector2,
                    rotatedVector1,
                    rotatedVector2
                );

            var multivector =
                rotor2.Multivector.EGp(rotor1.Multivector);

            // The product of two simple rotors is a simple rotor in 3 dimensions, but it
            // generally has a 4-vector part in higher dimensions
            if (!multivector.GetKVectorPart(4).IsNearZero())
                throw new InvalidOperationException("No single simple rotor maps between the given vector pairs, use CreatePureRotorSequence() instead");

            return XGaFloat64PureRotor.Create(
                multivector.Scalar(),
                multivector.GetBivectorPart()
            );
        }


        /// <summary>
        /// Creates the Euclidean scaling rotor 2D.
        /// </summary>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <returns>The Euclidean scaling rotor 2D.</returns>
        public XGaFloat64EuclideanScalingRotor2D CreateEuclideanScalingRotor2D(XGaFloat64Vector targetVector)
        {
            Debug.Assert(
                Processor.HasSameSignature(targetVector.Processor)
            );

            var u1 = this[0];
            var u2 = this[1];

            var v1 = targetVector[0];
            var v2 = targetVector[1];

            var uNorm = Float64Utils.Hypot(u1, u2);

            u1 /= uNorm;
            u2 /= uNorm;
            v1 /= uNorm;
            v2 /= uNorm;

            var vNorm = Float64Utils.Hypot(v1, v2);
            var vuDot = v1 * u1 + v2 * u2;
            var vuWedge = v1 * u2 - v2 * u1;

            // a0^2 - a12^2 = v . u and 2 a0 a12 = v ^ u. Compute the larger scalar from the
            // sum of two positive numbers, and the other from the product, so that no
            // cancellation happens for any angle between the two vectors
            double a0, a12;
            if (vuDot >= 0)
            {
                a0 = Math.Sqrt((vNorm + vuDot) / 2);
                a12 = a0 == 0d ? 0d : vuWedge / (2 * a0);
            }
            else
            {
                a12 = Math.Sqrt((vNorm - vuDot) / 2);

                if (vuWedge < 0) a12 = -a12;

                a0 = vuWedge / (2 * a12);
            }

            return XGaFloat64EuclideanScalingRotor2D.Create(Processor, a0, a12);
        }

        /// <summary>
        /// Creates the Euclidean scaling rotor squared 2D.
        /// </summary>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <returns>The Euclidean scaling rotor squared 2D.</returns>
        public XGaFloat64EuclideanScalingRotorSquared2D CreateEuclideanScalingRotorSquared2D(XGaFloat64Vector targetVector)
        {
            var u1 = this[0];
            var u2 = this[1];

            var v1 = targetVector[0];
            var v2 = targetVector[1];

            var uNormSquared = u1 * u1 + u2 * u2;

            var a0 = (v1 * u1 + v2 * u2) / uNormSquared;
            var a12 = (v1 * u2 - v2 * u1) / uNormSquared;

            return XGaFloat64EuclideanScalingRotorSquared2D.Create(Processor, a0, a12);
        }


        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source vector into the target vector
        /// </summary>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <param name="assumeUnitVectors">If true, the input vectors are assumed to have unit norm (no normalization is done).</param>
        /// <returns>The Euclidean pure rotor.</returns>
        public XGaFloat64PureScalingRotor CreateEuclideanPureRotor(XGaFloat64Vector targetVector, bool assumeUnitVectors = false)
        {
            var (cosHalfAngle, sinHalfAngle, unitPlane) =
                XGaFloat64RotorUtils.GetEuclideanRotationHalfAngleAndPlane(this, targetVector);

            if (sinHalfAngle == 0)
                return Processor.IdentityPureScalingRotor();

            var bivectorPart =
                unitPlane.Times(sinHalfAngle);

            return XGaFloat64PureScalingRotor.Create(
                cosHalfAngle + bivectorPart,
                cosHalfAngle - bivectorPart
            );
        }

        /// <summary>
        /// Create a scaled pure Euclidean rotor that rotates and
        /// scales the given source vector into the target vector
        /// </summary>
        /// <param name="targetVector">The vector giving the target direction.</param>
        /// <returns>The Euclidean pure scaling rotor.</returns>
        public XGaFloat64PureScalingRotor CreateEuclideanPureScalingRotor(XGaFloat64Vector targetVector)
        {
            return CreatePureScalingRotor(targetVector);
        }

        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source basis vector
        /// into the target vector
        /// </summary>
        /// <param name="targetBasisVectorIndex">The target basis vector index.</param>
        /// <param name="assumeUnitVector">The assume unit vector.</param>
        /// <returns>The pure scaling rotor to basis vector.</returns>
        public XGaFloat64PureScalingRotor CreatePureScalingRotorToBasisVector(int targetBasisVectorIndex, bool assumeUnitVector = false)
        {
            return XGaFloat64RotorUtils.CreateEuclideanPureScalingRotor(
                this,
                Processor.VectorTerm(targetBasisVectorIndex),
                assumeUnitVector ? 1d : 1d / EMagnitude()
            );
        }

        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source vector
        /// into the target basis vector
        /// </summary>
        /// <param name="targetBasisVectorIndex">The target basis vector index.</param>
        /// <param name="assumeUnitVector">The assume unit vector.</param>
        /// <returns>The pure rotor to basis vector.</returns>
        public XGaFloat64PureScalingRotor CreatePureRotorToBasisVector(int targetBasisVectorIndex, bool assumeUnitVector = false)
        {
            return XGaFloat64RotorUtils.CreateEuclideanPureScalingRotor(
                this,
                Processor.VectorTerm(targetBasisVectorIndex),
                1d
            );
        }

        /// <summary>
        /// Creates the Euclidean pure rotor.
        /// </summary>
        /// <param name="sourceVector2">The second source vector.</param>
        /// <param name="targetVector1">The first target vector.</param>
        /// <param name="targetVector2">The second target vector.</param>
        /// <param name="assumeUnitVectors">If true, the input vectors are assumed to have unit norm (no normalization is done).</param>
        /// <returns>The Euclidean pure rotor.</returns>
        public XGaFloat64PureScalingRotor CreateEuclideanPureRotor(XGaFloat64Vector sourceVector2, XGaFloat64Vector targetVector1, XGaFloat64Vector targetVector2, bool assumeUnitVectors = false)
        {
            var (rotor1, rotor2) =
                XGaFloat64RotorUtils.GetEuclideanVectorPairRotors(
                    this,
                    sourceVector2,
                    targetVector1,
                    targetVector2
                );

            var multivector =
                rotor2.Multivector.EGp(rotor1.Multivector);

            // The product of two simple rotors is a simple rotor in 3 dimensions, but it
            // generally has a 4-vector part in higher dimensions
            if (!multivector.GetKVectorPart(4).IsNearZero())
                throw new InvalidOperationException("No single simple rotor maps between the given vector pairs, use CreatePureRotorSequence() instead");

            return XGaFloat64PureScalingRotor.Create(
                multivector.Scalar(),
                multivector.GetBivectorPart()
            );
        }


        /// <summary>
        /// Converts this object to a pure reflector.
        /// </summary>
        /// <returns>The pure reflector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureReflector ToPureReflector()
        {
            return XGaFloat64PureReflector.Create(this);
        }
        
        
        /// <summary>
        /// Gets the Euclidean projection coefficients.
        /// </summary>
        /// <param name="basisVectorList">The basis vector list.</param>
        /// <returns>The Euclidean projection coefficients.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Vector<double> GetEuclideanProjectionCoefficients(IEnumerable<XGaFloat64Vector> basisVectorList)
        {
            return basisVectorList
                .Select(basisVector => ESp(basisVector))
                .ToMathNetDenseVector();
        }

        /// <summary>
        /// Gets the metric projection coefficients.
        /// </summary>
        /// <param name="basisVectorList">The basis vector list.</param>
        /// <returns>The metric projection coefficients.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Vector<double> GetMetricProjectionCoefficients(IEnumerable<XGaFloat64Vector> basisVectorList)
        {
            return basisVectorList
                .Select(basisVector => Sp(basisVector))
                .ToMathNetDenseVector();
        }

        
        /// <summary>
        /// Projects a vector onto the subspace spanned by the given basis
        /// </summary>
        public XGaFloat64Vector ReconstructFromMetricSubspace(IEnumerable<XGaFloat64Vector> basis)
        {
            var composer = Processor.CreateVectorComposer();

            foreach (var basisVector in basis)
            {
                var coefficient = Sp(basisVector) / basisVector.SpSquared();

                //if (Math.Abs(coefficient) < ZeroTolerance) continue;
                if (coefficient.IsZero()) continue;

                composer.AddKVectorScaled(basisVector, coefficient);
            }

            return composer.GetVector();
        }
        
        /// <summary>
        /// Projects a vector onto the subspace spanned by the given basis
        /// </summary>
        public XGaFloat64Vector ReconstructFromEuclideanSubspace(IEnumerable<XGaFloat64Vector> basis)
        {
            var composer = Processor.CreateVectorComposer();

            foreach (var basisVector in basis)
            {
                var coefficient = ESp(basisVector);

                //if (Math.Abs(coefficient) < ZeroTolerance) continue;
                if (coefficient.IsZero()) continue;

                composer.AddKVectorScaled(basisVector, coefficient);
            }

            return composer.GetVector();
        }

    }

    public sealed partial class XGaFloat64Bivector
    {

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector ReflectOn(XGaFloat64KVector subspace)
        {
            Debug.Assert(subspace.IsNearBlade());

            return subspace
                .Gp(this)
                .Gp(subspace.VersorInverse())
                .GetBivectorPart();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector ReflectDirectOnDirect(XGaFloat64KVector subspace)
        {
            return ReflectOn(subspace);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector ReflectDirectOnDual(XGaFloat64KVector subspace)
        {
            return ReflectOn(subspace);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector ReflectDualOnDirect(XGaFloat64KVector subspace, int vSpaceDimensions)
        {
            var mv1 = ReflectOn(subspace);

            var n = (Grade + 1) * (subspace.Grade + 1) + vSpaceDimensions - 1;

            return n.IsOdd() ? -mv1 : mv1;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector ReflectDualOnDual(XGaFloat64KVector subspace)
        {
            var mv1 = ReflectOn(subspace);

            return subspace.IsOdd() ? -mv1 : mv1;
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector ProjectOn(XGaFloat64KVector subspace, bool useSubspaceInverse)
        {
            Debug.Assert(subspace.IsNearBlade());

            var subspaceInverse =
                useSubspaceInverse
                    ? subspace.VersorInverse()
                    : subspace;

            return Lcp(subspaceInverse).Gp(subspace).GetBivectorPart();
        }
        
        


    }

    public sealed partial class XGaFloat64HigherKVector
    {

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector ReflectOn(XGaFloat64KVector subspace)
        {
            Debug.Assert(subspace.IsNearBlade());

            return subspace
                .Gp(this)
                .Gp(subspace.VersorInverse())
                .GetHigherKVectorPart(Grade);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector ReflectDirectOnDirect(XGaFloat64KVector subspace)
        {
            var mv1 = ReflectOn(subspace);

            var n = Grade * (subspace.Grade + 1);

            return n.IsOdd() ? -mv1 : mv1;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector ReflectDirectOnDual(XGaFloat64KVector subspace)
        {
            var mv1 = ReflectOn(subspace);

            var n = Grade * subspace.Grade;

            return n.IsOdd() ? -mv1 : mv1;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector ReflectDualOnDirect(XGaFloat64KVector subspace, int vSpaceDimensions)
        {
            var mv1 = ReflectOn(subspace);

            var n = (Grade + 1) * (subspace.Grade + 1) + vSpaceDimensions - 1;

            return n.IsOdd() ? -mv1 : mv1;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector ReflectDualOnDual(XGaFloat64KVector subspace)
        {
            var mv1 = ReflectOn(subspace);

            var n = (Grade + 1) * subspace.Grade;

            return n.IsOdd() ? -mv1 : mv1;
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector ProjectOn(XGaFloat64KVector subspace, bool useSubspaceInverse)
        {
            Debug.Assert(subspace.IsNearBlade());

            var subspaceInverse =
                useSubspaceInverse
                    ? subspace.VersorInverse()
                    : subspace;

            return Lcp(subspaceInverse).Gp(subspace).GetHigherKVectorPart(Grade);
        }

    }
}
