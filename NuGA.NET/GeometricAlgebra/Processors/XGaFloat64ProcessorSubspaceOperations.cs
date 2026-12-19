using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Subspaces;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Processors
{
    public partial class XGaFloat64Processor
    {
        /// <summary>
        /// Creates the scalar subspace.
        /// </summary>
        /// <returns>The scalar subspace.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Subspace CreateScalarSubspace()
        {
            return new XGaFloat64Subspace(
                ScalarOne
            );
        }

        /// <summary>
        /// Creates the vector subspace.
        /// </summary>
        /// <param name="index">The zero-based index of the basis vector.</param>
        /// <returns>The vector subspace.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Subspace CreateVectorSubspace(int index)
        {
            return new XGaFloat64Subspace(
                VectorTerm(index, 1d)
            );
        }

        /// <summary>
        /// Creates the bivector subspace.
        /// </summary>
        /// <param name="index">The zero-based index of the basis vector.</param>
        /// <returns>The bivector subspace.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Subspace CreateBivectorSubspace(ulong index)
        {
            var id = 
                index.BasisBivectorIndexToId();

            return new XGaFloat64Subspace(
                KVectorTerm(id, 1d)
            );
        }

        /// <summary>
        /// Creates the bivector subspace.
        /// </summary>
        /// <param name="index1">The zero-based index of the first basis vector.</param>
        /// <param name="index2">The zero-based index of the second basis vector.</param>
        /// <returns>The bivector subspace.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Subspace CreateBivectorSubspace(int index1, int index2)
        {
            var id =
                IndexSetUtils.IndexPairToUInt64IndexSetBitPattern(index1, index2);

            return new XGaFloat64Subspace(
                KVectorTerm(id, 1d)
            );
        }

        /// <summary>
        /// Creates the subspace.
        /// </summary>
        /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
        /// <returns>The subspace.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Subspace CreateSubspace(ulong id)
        {
            return new XGaFloat64Subspace(
                KVectorTerm(id, 1d)
            );
        }

        /// <summary>
        /// Creates the subspace.
        /// </summary>
        /// <param name="grade">The grade.</param>
        /// <param name="index">The zero-based index of the basis vector.</param>
        /// <returns>The subspace.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Subspace CreateSubspace(int grade, ulong index)
        {
            var id = 
                BasisBladeUtils.BasisBladeGradeIndexToId((uint) grade, index);

            return new XGaFloat64Subspace(
                KVectorTerm(id, 1d)
            );
        }

        /// <summary>
        /// Creates the pseudo-scalar subspace.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The pseudo-scalar subspace.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Subspace CreatePseudoScalarSubspace(int vSpaceDimensions)
        {
            return new XGaFloat64Subspace(
                PseudoScalar(vSpaceDimensions)
            );
        }

    }
}
