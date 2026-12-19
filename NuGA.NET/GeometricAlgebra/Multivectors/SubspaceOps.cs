using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Frames;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.LinearMaps.Reflectors;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.GeometricAlgebra.Subspaces;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Angles;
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
        /// Applies the gram schmidt.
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
        /// Applies the gram schmidt.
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
        /// Applies the gram schmidt.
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
        /// Applies the gram schmidt.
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
        /// Applies the gram schmidt.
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
        /// Applies the gram schmidt by projections.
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
        /// Applies the gram schmidt by projections.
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
        /// Applies the gram schmidt by projections.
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
        /// Applies the gram schmidt by projections.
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
        /// Applies the gram schmidt by projections.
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
        /// Gets the unit normal vector.
        /// </summary>
        /// <returns>The unit normal vector.</returns>
        public XGaFloat64Vector GetUnitNormalVector()
        {
            var (minValueId, minValue) =
                GetMinScalarMagnitudeIdScalar();

            var composer = Processor.CreateVectorComposer().SetKVector(this);

            var sum = 0d;
            foreach (var (id, scalar) in IdScalarPairs)
            {
                if (id == minValueId) continue;

                var signature = Processor.Signature(id);

                if (signature.IsPositive)
                {
                    sum += scalar;
                    composer.SetTerm(id, minValue);
                }
                else if (signature.IsNegative)
                {
                    sum -= scalar;
                    composer.SetTerm(id, -minValue);
                }
            }

            composer.SetTerm(minValueId, -sum);
            composer.Divide(composer.Norm().ScalarValue);

            return composer.GetVector();
        }

        /// <summary>
        /// Gets the e unit normal vector.
        /// </summary>
        /// <returns>The e unit normal vector.</returns>
        public XGaFloat64Vector GetEUnitNormalVector()
        {
            var (minValueId, minValue) =
                GetMinScalarMagnitudeIdScalar();

            var composer = Processor.CreateVectorComposer().SetKVector(this);

            var sum = 0d;
            foreach (var (id, scalar) in IdScalarPairs)
            {
                if (id == minValueId) continue;

                sum += scalar;
                composer.SetTerm(id, minValue);
            }

            composer.SetTerm(minValueId, -sum);
            composer.Divide(composer.Norm().ScalarValue);

            return composer.GetVector();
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
            var angleCos = ESp(vector2);

            if (!assumeUnitVectors)
                angleCos /= EMagnitude() * vector2.EMagnitude();

            return angleCos.CosToPolarAngle();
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
            // Compute inverse of 3D pseudo-scalar = -e123
            var pseudoScalarInverse =
                Processor.PseudoScalarInverse(3);

            // Compute the smallest angle between source and target vectors
            var cosAngle0 =
                ESp(targetVector);

            // Define a rotor S with angle theta in the plane orthogonal to targetVector - this
            var rotorSBlade =
                (targetVector - this).EGp(
                    pseudoScalarInverse
                ).GetBivectorPart();

            var rotorS = rotorSBlade.ToEuclideanPureRotor(angleTheta);

            // Define parametric 2-blade of rotation
            // The actual plane of rotation is made by rotating the plane containing
            // this and targetVector by angle theta in the plane orthogonal to
            // targetVector - this using rotor S
            var rotorBlade =
                rotorS.OmMap(targetVector.Op(this));

            var sinAngleThetaSquare = angleTheta.Sin().Square();

            // Define parametric angle of rotation
            var rotorAngle =
                (1 + 2 * (cosAngle0 - 1) / (2 - sinAngleThetaSquare * (cosAngle0 + 1))).ArcCos().RadiansToPolarAngle();

            // Math.Acos(1 + 2 * (cosAngle0 - 1) / (2 - Math.Pow(Math.Sin(angleTheta), 2) * (cosAngle0 + 1)));

            // Return the final rotor taking v1 into v2
            return rotorBlade.ToEuclideanPureRotor(rotorAngle);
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
            var k = sourceAxis.Index;
            var vNorm = assumeUnitVector
                ? 1d
                : EMagnitude();

            var ek = Processor.VectorTerm(k);

            var vk1 = vNorm + (sourceAxis.IsPositive ? this[k] : -this[k]);
            var vOpAxis = sourceAxis.IsPositive ? Op(ek) : ek.Op(this);

            return XGaFloat64PureScalingRotor.Create(
                (vk1 / 2).Sqrt(),
                vOpAxis / (vk1 * 2).Sqrt()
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
            var k = targetAxis.Index;
            var vNorm =
                assumeUnitVector
                    ? 1d
                    : EMagnitude();

            var vNorm2 =
                assumeUnitVector
                    ? 2d
                    : 2d * EMagnitudeSquared();

            var ek = Processor.VectorTerm(k);

            var vk1 = vNorm + (targetAxis.IsPositive ? this[k] : -this[k]);
            var vOpAxis = targetAxis.IsPositive ? ek.Op(this) : Op(ek);

            return XGaFloat64PureScalingRotor.Create(
                (vk1 / vNorm2).Sqrt(),
                vOpAxis / (vk1 * vNorm2).Sqrt()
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
            var k = sourceAxis.Index;

            var v =
                assumeUnitVector
                    ? this
                    : DivideByEMagnitude();

            var ek = Processor.VectorTerm(k);

            var vk1 = 1 + (sourceAxis.IsPositive ? v[k] : -v[k]);
            var vOpAxis = sourceAxis.IsPositive ? v.Op(ek) : ek.Op(v);

            return XGaFloat64PureRotor.Create(
                (vk1 / 2).Sqrt(),
                vOpAxis / (vk1 * 2).Sqrt()
            );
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
            var k = targetAxis.Index;

            var v =
                assumeUnitVector
                    ? this
                    : DivideByEMagnitude();

            var ek = Processor.VectorTerm(k);

            var vk1 = 1 + (targetAxis.IsPositive ? v[k] : -v[k]);
            var vOpAxis = targetAxis.IsPositive ? ek.Op(v) : v.Op(ek);

            return XGaFloat64PureRotor.Create(
                (vk1 / 2).Sqrt(),
                vOpAxis / (vk1 * 2).Sqrt()
            );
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
            var k = targetAxis.Index;

            var v =
                assumeUnitVector
                    ? this
                    : DivideByEMagnitude();

            var ek = Processor.VectorTerm(k);

            var vk1 = 1 + (targetAxis.IsPositive ? v[k] : -v[k]);
            var vOpAxis = targetAxis.IsPositive ? ek.Op(v) : v.Op(ek);

            return XGaFloat64PureRotor.Create(
                (vk1 / 2).Sqrt(),
                vOpAxis / (vk1 * 2).Sqrt()
            );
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
            var rotor1 =
                CreatePureRotor(
                    targetVector1,
                    assumeUnitVectors
                );

            var rotor2 =
                rotor1.OmMap(sourceVector2).CreatePureRotor(
                    targetVector2,
                    assumeUnitVectors
                );

            //var rotor = 
            //    rotor2.Multivector.EGp(rotor1.Multivector);

            //var (scalar, bivector) = rotor.GetScalarBivectorParts();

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
            var inputFrame = XGaFloat64VectorFrameSpecs
                .CreateLinearlyIndependentSpecs()
                .CreateVectorFrame(
                    this,
                    inputVector2
                );

            var rotatedFrame = XGaFloat64VectorFrameSpecs
                .CreateLinearlyIndependentSpecs()
                .CreateVectorFrame(
                    rotatedVector1,
                    rotatedVector2
                );

            var rotor = XGaFloat64PureRotorSequence.CreateFromEuclideanFrames(
                baseSpaceDimensions,
                inputFrame,
                rotatedFrame
            ).GetFinalRotor();

            var (scalar, bivector) = rotor.Multivector.GetScalarBivectorParts();

            return XGaFloat64PureRotor.Create(scalar.ScalarValue, bivector);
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

            var vuDot = v1 * u1 + v2 * u2;
            var uNormSquared = u1 * u1 + u2 * u2;
            var vNormSquared = v1 * v1 + v2 * v2;

            var t1 = (vNormSquared / uNormSquared).Sqrt();
            var t2 = vuDot / uNormSquared;

            var vuWedgeScalar = (v1 * u2 - v2 * u1).Sign();

            var a0 = ((t1 + t2) / 2).Sqrt();
            var a12 = ((t1 - t2) / 2).Sqrt() * vuWedgeScalar;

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
            var scalingFactor = (targetVector.EMagnitude() / EMagnitude()).Sqrt();

            var (cosHalfAngle, sinHalfAngle, unitPlane) =
                XGaFloat64RotorUtils.GetEuclideanRotationHalfAngleAndPlane(this, targetVector);

            if (sinHalfAngle == 0)
                return Processor.IdentityScalingRotor(scalingFactor);

            var scalarPart =
                scalingFactor * cosHalfAngle;

            var bivectorPart =
                unitPlane.Times(scalingFactor * sinHalfAngle);

            return XGaFloat64PureScalingRotor.Create(
                scalarPart + bivectorPart
            );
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
            var processor = Metric;
            var k = targetBasisVectorIndex;
            var vNorm =
                assumeUnitVector
                    ? 1d
                    : EMagnitude();

            var v =
                assumeUnitVector
                    ? this
                    : this / vNorm;

            var ek = processor.BasisVector(k).ToKVector();

            var vk = v.Scalar(k);
            var vk1 = 1 + vk;

            return XGaFloat64PureScalingRotor.Create(
                (vk1 / vNorm / 2).Sqrt() + ek.Op(v) / (vNorm * vk1 * 2).Sqrt()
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
            var processor = Metric;
            var k = targetBasisVectorIndex;

            var v =
                assumeUnitVector
                    ? this
                    : Divide(EMagnitude());

            var ek = processor.BasisVector(k).ToKVector();

            var vk = v.Scalar(k);
            var vk1 = 1 + vk;

            return XGaFloat64PureScalingRotor.Create(
                (vk1 / 2).Sqrt() + ek.Op(v) / (2 * vk1).Sqrt()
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
            var rotor1 =
                CreateEuclideanPureRotor(
                    targetVector1,
                    assumeUnitVectors
                );

            var rotor2 =
                rotor1.OmMap(sourceVector2)
                    .GetVectorPart()
                    .CreateEuclideanPureRotor(
                        targetVector2,
                        assumeUnitVectors
                    );

            var multivector =
                rotor2.Multivector.EGp(rotor1.Multivector);

            return XGaFloat64PureScalingRotor.Create(multivector);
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
                var coefficient = Sp(basisVector);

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
