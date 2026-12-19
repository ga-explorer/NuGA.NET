using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.GeometricAlgebra.Structures;

namespace NuGA.NET.GeometricAlgebra.GuidedBinaryTraversal;

/// <summary>
/// Extension methods and helper functions for GA guided binary traversal operations.
/// </summary>
public static class GaGbtUtils
{
    /// <summary>
    /// Creates the guided binary traversal multivector stack.
    /// </summary>
    /// <param name="basisSet">The basis set.</param>
    /// <param name="capacity">The initial capacity.</param>
    /// <param name="binaryTrie">The binary trie.</param>
    /// <returns>The guided binary traversal multivector stack.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static GaGbtMultivectorBinaryTrieStack CreateGbtMultivectorStack(this XGaFloat64Processor basisSet, int capacity, GaMultivectorBinaryTrie binaryTrie)
    {
        return new GaGbtMultivectorBinaryTrieStack(basisSet, capacity, binaryTrie);
    }

    /// <summary>
    /// Creates the guided binary traversal products stack.
    /// </summary>
    /// <param name="basisSet">The basis set.</param>
    /// <param name="treeDepth">The tree depth.</param>
    /// <param name="mvBinaryTrie1">The first multivector binary trie.</param>
    /// <param name="mvBinaryTrie2">The second multivector binary trie.</param>
    /// <returns>The guided binary traversal products stack.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static GaGbtMultivectorProductsBinaryTrieStack CreateGbtProductsStack(this XGaFloat64Processor basisSet, int treeDepth, GaMultivectorBinaryTrie mvBinaryTrie1, GaMultivectorBinaryTrie mvBinaryTrie2)
    {
        //var treeDepth = (int) basisSet.VSpaceDimensions;

        var capacity = (treeDepth + 1) * (treeDepth + 1);
            
        var stack1 = basisSet.CreateGbtMultivectorStack(capacity, mvBinaryTrie1);
        var stack2 = basisSet.CreateGbtMultivectorStack(capacity, mvBinaryTrie2);

        return new GaGbtMultivectorProductsBinaryTrieStack(stack1, stack2);
    }
}