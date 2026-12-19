using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using System.Text;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Structures;

/// <summary>
/// This class contains an internal read-only list of type double and a binary tree
/// index with fixed number of levels. The structure of this tree is fixed but the values
/// in the leaf nodes can be updated.
/// </summary>
public sealed class GaMultivectorBinaryTrie : 
    IReadOnlyCollection<double>
{
    private readonly List<Pair<int>> _internalNodesList;

    private readonly IReadOnlyList<ulong> _leafNodeIDsList;

    private double[] _leafNodeScalarsArray;


    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count 
        => _leafNodeScalarsArray.Length;

    /// <summary>
    /// Gets the tree depth.
    /// </summary>
    public int TreeDepth { get; }

    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public uint VSpaceDimensions 
        => (uint) TreeDepth;

    /// <summary>
    /// Gets the GA space dimensions.
    /// </summary>
    public ulong GaSpaceDimensions 
        => 1UL << TreeDepth;

    /// <summary>
    /// Gets or sets the default scalar.
    /// </summary>
    public double DefaultScalar { get; set; }
        = default;
        
    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    public double this[int id] 
    {
        get => 
            TryGetLeafNodeIndex((ulong) id, out var index)
                ? _leafNodeScalarsArray[index] 
                : DefaultScalar;
        set
        {
            if (TryGetLeafNodeIndex((ulong) id, out var index))
                _leafNodeScalarsArray[index] = value;

            throw new IndexOutOfRangeException();
        }
    }

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    public double this[ulong id] 
    {
        get => 
            TryGetLeafNodeIndex(id, out var index)
                ? _leafNodeScalarsArray[index] 
                : DefaultScalar;
        set
        {
            if (TryGetLeafNodeIndex(id, out var index))
                _leafNodeScalarsArray[index] = value;

            throw new IndexOutOfRangeException();
        }
    }

    /// <summary>
    /// Gets the root node index.
    /// </summary>
    public int RootNodeIndex
        => 0;

    /// <summary>
    /// Gets the root node.
    /// </summary>
    public Pair<int> RootNode 
        => _internalNodesList[0];


    private GaMultivectorBinaryTrie(int treeDepth, List<Pair<int>> internalNodesList, IReadOnlyList<ulong> leafNodeIDsList, double[] leafNodeScalarsArray)
    {
        TreeDepth = treeDepth;
        _leafNodeIDsList = leafNodeIDsList;
        _internalNodesList = internalNodesList;

        _leafNodeScalarsArray = new double[_leafNodeIDsList.Count];

        leafNodeScalarsArray.CopyTo(_leafNodeScalarsArray, 0);

        ConstructIndexTree();
    }

    /// <summary>
    /// Initializes a new instance of the <c>GaMultivectorBinaryTrie</c> type.
    /// </summary>
    /// <param name="treeDepth">The tree depth.</param>
    /// <param name="leafNodeIDsList">The leaf node IDs list.</param>
    internal GaMultivectorBinaryTrie(int treeDepth, IReadOnlyList<ulong> leafNodeIDsList)
    {
        if (treeDepth < 1)
            throw new ArgumentOutOfRangeException(nameof(treeDepth));

        TreeDepth = treeDepth;
        _leafNodeIDsList = leafNodeIDsList;
        _leafNodeScalarsArray = new double[_leafNodeIDsList.Count];
        _internalNodesList = new List<Pair<int>>(_leafNodeIDsList.Count);

        ConstructIndexTree();
    }
        
    /// <summary>
    /// Initializes a new instance of the <c>GaMultivectorBinaryTrie</c> type.
    /// </summary>
    /// <param name="treeDepth">The tree depth.</param>
    /// <param name="leafNodes">The leaf nodes.</param>
    internal GaMultivectorBinaryTrie(int treeDepth, IReadOnlyDictionary<ulong, double> leafNodes)
    {
        if (treeDepth < 1)
            throw new ArgumentOutOfRangeException(nameof(treeDepth));

        TreeDepth = treeDepth;
        _leafNodeIDsList = leafNodes.Keys.ToArray();
        _leafNodeScalarsArray = leafNodes.Values.ToArray();
        _internalNodesList = new List<Pair<int>>(_leafNodeIDsList.Count);

        ConstructIndexTree();
    }

    /// <summary>
    /// Initializes a new instance of the <c>GaMultivectorBinaryTrie</c> type.
    /// </summary>
    /// <param name="treeDepth">The tree depth.</param>
    /// <param name="leafNodeIDsList">The leaf node IDs list.</param>
    /// <param name="leafNodeScalarsList">The leaf node scalars list.</param>
    internal GaMultivectorBinaryTrie(int treeDepth, IReadOnlyList<ulong> leafNodeIDsList, IReadOnlyCollection<double> leafNodeScalarsList)
    {
        if (treeDepth < 1)
            throw new ArgumentOutOfRangeException(nameof(treeDepth));

        if (leafNodeIDsList.Count != leafNodeScalarsList.Count)
            throw new InvalidOperationException();

        TreeDepth = treeDepth;
        _leafNodeIDsList = leafNodeIDsList;
        _leafNodeScalarsArray = leafNodeScalarsList.ToArray();
        _internalNodesList = new List<Pair<int>>(_leafNodeIDsList.Count);

        ConstructIndexTree();
    }
        
    /// <summary>
    /// Initializes a new instance of the <c>GaMultivectorBinaryTrie</c> type.
    /// </summary>
    /// <param name="treeDepth">The tree depth.</param>
    /// <param name="binaryTree">The binary tree.</param>
    internal GaMultivectorBinaryTrie(int treeDepth, GaMultivectorBinaryTrie binaryTree)
    {
        Debug.Assert(treeDepth >= binaryTree.TreeDepth);

        TreeDepth = treeDepth;

        _leafNodeIDsList = binaryTree._leafNodeIDsList;
        _leafNodeScalarsArray = new double[binaryTree.Count];
        binaryTree._leafNodeScalarsArray.CopyTo(_leafNodeScalarsArray, 0);

        if (treeDepth == binaryTree.TreeDepth)
        {
            _internalNodesList = binaryTree._internalNodesList;

            return;
        }

        _internalNodesList = new List<Pair<int>>(_leafNodeIDsList.Count);

        ConstructIndexTree();
    }

    /// <summary>
    /// Initializes a new instance of the <c>GaMultivectorBinaryTrie</c> type.
    /// </summary>
    /// <param name="binaryTree">The binary tree.</param>
    internal GaMultivectorBinaryTrie(GaMultivectorBinaryTrie binaryTree)
    {
        TreeDepth = binaryTree.TreeDepth;
        _internalNodesList = binaryTree._internalNodesList;
        _leafNodeIDsList = binaryTree._leafNodeIDsList;
        _leafNodeScalarsArray = new double[binaryTree.Count];
        binaryTree._leafNodeScalarsArray.CopyTo(_leafNodeScalarsArray, 0);
    }

        
    /// <summary>
    /// Gets the scalar.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetScalar(ulong id)
    {
        return TryGetLeafNodeIndex(id, out var index)
            ? _leafNodeScalarsArray[index]
            : DefaultScalar;
    }

    /// <summary>
    /// Gets the indices.
    /// </summary>
    /// <returns>The indices.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<ulong> GetIndices()
    {
        return _leafNodeIDsList;
    }

    /// <summary>
    /// Gets the scalars.
    /// </summary>
    /// <returns>The scalars.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<double> GetScalars()
    {
        return _leafNodeScalarsArray;
    }

    private void ConstructIndexTree()
    {
        var emptyInternalNode = new Pair<int>(-1, -1);

        _internalNodesList.Clear();
        _internalNodesList.Add(new Pair<int>(-1, -1));

        for (var i = 0; i < Count; i++)
        {
            var id = _leafNodeIDsList[i];
            var bitMask = 1UL << (TreeDepth - 1);
            var index = 0;

            while (bitMask != 1)
            {
                var (childIndex0, childIndex1) = _internalNodesList[index];

                if ((bitMask & id) == 0)
                {
                    if (childIndex0 < 0)
                    {
                        var newIndex = _internalNodesList.Count;

                        _internalNodesList[index] = new Pair<int>(newIndex, childIndex1);

                        _internalNodesList.Add(emptyInternalNode);

                        index = newIndex;
                    }
                    else
                        index = childIndex0;
                }
                else
                {
                    if (childIndex1 < 0)
                    {
                        var newIndex = _internalNodesList.Count;

                        _internalNodesList[index] = new Pair<int>(childIndex0, newIndex);

                        _internalNodesList.Add(emptyInternalNode);

                        index = newIndex;
                    }
                    else
                        index = childIndex1;
                }

                bitMask >>= 1;
            }

            var (leafIndex0, leafIndex1) = _internalNodesList[index];

            if ((id & 1) == 0)
            {
                if (leafIndex0 < 0)
                    _internalNodesList[index] = new Pair<int>(i, leafIndex1);
                else
                    throw new InvalidOperationException();
            }
            else
            {
                if (leafIndex1 < 0)
                    _internalNodesList[index] = new Pair<int>(leafIndex0, i);
                else
                    throw new InvalidOperationException();
            }
        }
    }

    /// <summary>
    /// Clears the scalars.
    /// </summary>
    /// <returns>The resulting GA multivector binary trie.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorBinaryTrie ClearScalars()
    {
        _leafNodeScalarsArray = new double[Count];
        return this;
    }

    /// <summary>
    /// Gets the internal node by index.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The internal node by index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<int> GetInternalNodeByIndex(int index)
    {
        return _internalNodesList[index];
    }

    /// <summary>
    /// Gets the leaf node by index.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The leaf node by index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Tuple<ulong, double> GetLeafNodeByIndex(int index)
    {
        return new Tuple<ulong, double>(
            _leafNodeIDsList[index],
            _leafNodeScalarsArray[index]
        );
    }

    /// <summary>
    /// Gets the leaf node id by index.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The leaf node id by index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong GetLeafNodeIdByIndex(int index)
    {
        return _leafNodeIDsList[index];
    }

    /// <summary>
    /// Gets the leaf node scalar by index.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The leaf node scalar by index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetLeafNodeScalarByIndex(int index)
    {
        return _leafNodeScalarsArray[index];
    }

    /// <summary>
    /// Sets the leaf node scalar by index.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <param name="value">The value.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorBinaryTrie SetLeafNodeScalarByIndex(int index, double value)
    {
        _leafNodeScalarsArray[index] = value;

        return this;
    }
        
    /// <summary>
    /// Tries to the get leaf node index.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool TryGetLeafNodeIndex(ulong id, out int index)
    {
        var bitMask = 1UL << (TreeDepth - 1);
        index = 0;

        while (bitMask != 1UL)
        {
            var (childIndex0, childIndex1) = _internalNodesList[index];

            if ((bitMask & id) == 0)
            {
                if (childIndex0 < 0)
                {
                    index = -1;
                    return false;
                }
                    
                index = childIndex0;
            }
            else
            {
                if (childIndex1 < 0)
                {
                    index = -1;
                    return false;
                }
                    
                index = childIndex1;
            }

            bitMask >>= 1;
        }

        var (leafIndex0, leafIndex1) = _internalNodesList[index];

        if ((id & 1) == 0)
        {
            if (leafIndex0 < 0)
            {
                index = -1;
                return false;
            }

            index = leafIndex0;
        }
        else
        {
            if (leafIndex1 < 0)
            {
                index = -1;
                return false;
            }

            index = leafIndex1;
        }

        return true;
    }

    /// <summary>
    /// Determines whether this object contains index.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsIndex(ulong index)
    {
        return ContainsId(index);
    }

    /// <summary>
    /// Tries to the get scalar.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="value">The value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetScalar(ulong id, out double value)
    {
        if (TryGetLeafNodeIndex(id, out var index))
        {
            value = _leafNodeScalarsArray[index];
            return true;
        }

        value = DefaultScalar;
        return false;
    }

    /// <summary>
    /// Tries to the get leaf node index scalar.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <param name="value">The value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetLeafNodeIndexScalar(ulong id, out int index, out double value)
    {
        if (TryGetLeafNodeIndex(id, out index))
        {
            value = _leafNodeScalarsArray[index];
            return true;
        }

        value = DefaultScalar;
        return false;
    }
        
    /// <summary>
    /// Determines whether this object contains id.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool ContainsId(ulong id)
    {
        var bitMask = 1UL << (TreeDepth - 1);
        var index = 0;

        while (bitMask != 1)
        {
            var (childIndex0, childIndex1) = _internalNodesList[index];

            if ((bitMask & id) == 0)
            {
                if (childIndex0 < 0)
                    return false;

                index = childIndex0;
            }
            else
            {
                if (childIndex1 < 0)
                    return false;

                index = childIndex1;
            }

            bitMask >>= 1;
        }

        var (leafIndex0, leafIndex1) = _internalNodesList[index];

        if ((id & 1) == 0)
        {
            if (leafIndex0 < 0)
                return false;
        }
        else
        {
            if (leafIndex1 < 0)
                return false;
        }

        return true;
    }

    /// <summary>
    /// Gets the leaf node IDs.
    /// </summary>
    /// <returns>The leaf node IDs.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<ulong> GetLeafNodeIDs()
    {
        return _leafNodeIDsList;
    }
        
    /// <summary>
    /// Gets the id scalar records.
    /// </summary>
    /// <returns>The id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<ulong, double>> GetIdScalarRecords()
    {
        for (var i = 0; i < Count; i++)
            yield return new Tuple<ulong, double>(
                _leafNodeIDsList[i], 
                _leafNodeScalarsArray[i]
            );
    }


    /// <summary>
    /// Updates the scalars by id.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    public GaMultivectorBinaryTrie UpdateScalarsById(Func<ulong, double> mappingFunc)
    {
        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
        {
            var id = _leafNodeIDsList[i];

            _leafNodeScalarsArray[i] = mappingFunc(id);
        }

        return this;
    }

    /// <summary>
    /// Updates the scalars by id scalar.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    public GaMultivectorBinaryTrie UpdateScalarsByIdScalar(Func<ulong, double, double> mappingFunc)
    {
        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
        {
            var id = _leafNodeIDsList[i];

            _leafNodeScalarsArray[i] = mappingFunc(id, _leafNodeScalarsArray[i]);
        }

        return this;
    }

    /// <summary>
    /// Updates the scalars by index.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    public GaMultivectorBinaryTrie UpdateScalarsByIndex(Func<int, double> mappingFunc)
    {
        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
            _leafNodeScalarsArray[i] = mappingFunc(i);

        return this;
    }

    /// <summary>
    /// Updates the scalars by index scalar.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    public GaMultivectorBinaryTrie UpdateScalarsByIndexScalar(Func<int, double, double> mappingFunc)
    {
        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
            _leafNodeScalarsArray[i] = mappingFunc(i, _leafNodeScalarsArray[i]);

        return this;
    }

    /// <summary>
    /// Updates the scalars.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorBinaryTrie UpdateScalars(Func<double, double> mappingFunc)
    {
        _leafNodeScalarsArray = _leafNodeScalarsArray.Select(mappingFunc).ToArray();

        return this;
    }

    /// <summary>
    /// Gets the leaf node scalars array copy.
    /// </summary>
    /// <returns>The leaf node scalars array copy.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double[] GetLeafNodeScalarsArrayCopy()
    {
        var leafNodeScalarsArray = new double[_leafNodeScalarsArray.Length];

        _leafNodeScalarsArray.CopyTo(leafNodeScalarsArray, 0);

        return leafNodeScalarsArray;
    }

    /// <summary>
    /// Gets the leaf node scalars array copy by id.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The leaf node scalars array copy by id.</returns>
    public double[] GetLeafNodeScalarsArrayCopyById(Func<ulong, double> mappingFunc)
    {
        var leafNodeScalarsArray = new double[_leafNodeScalarsArray.Length];

        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
        {
            var id = _leafNodeIDsList[i];

            leafNodeScalarsArray[i] = mappingFunc(id);
        }

        return leafNodeScalarsArray;
    }

    /// <summary>
    /// Gets the leaf node scalars array copy by id scalar.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The leaf node scalars array copy by id scalar.</returns>
    public double[] GetLeafNodeScalarsArrayCopyByIdScalar(Func<ulong, double, double> mappingFunc)
    {
        var leafNodeScalarsArray = new double[_leafNodeScalarsArray.Length];

        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
        {
            var id = _leafNodeIDsList[i];

            leafNodeScalarsArray[i] = mappingFunc(id, _leafNodeScalarsArray[i]);
        }

        return leafNodeScalarsArray;
    }

    /// <summary>
    /// Gets the leaf node scalars array copy by index.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The leaf node scalars array copy by index.</returns>
    public double[] GetLeafNodeScalarsArrayCopyByIndex(Func<int, double> mappingFunc)
    {
        var leafNodeScalarsArray = new double[_leafNodeScalarsArray.Length];

        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
            leafNodeScalarsArray[i] = mappingFunc(i);

        return leafNodeScalarsArray;
    }

    /// <summary>
    /// Gets the leaf node scalars array copy by index scalar.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The leaf node scalars array copy by index scalar.</returns>
    public double[] GetLeafNodeScalarsArrayCopyByIndexScalar(Func<int, double, double> mappingFunc)
    {
        var leafNodeScalarsArray = new double[_leafNodeScalarsArray.Length];

        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
            leafNodeScalarsArray[i] = mappingFunc(i, _leafNodeScalarsArray[i]);

        return leafNodeScalarsArray;
    }

    /// <summary>
    /// Gets the leaf node scalars array copy by index scalar.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The leaf node scalars array copy by index scalar.</returns>
    public double[] GetLeafNodeScalarsArrayCopyByIndexScalar(Func<double, double> mappingFunc)
    {
        var leafNodeScalarsArray = new double[_leafNodeScalarsArray.Length];

        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
            leafNodeScalarsArray[i] = mappingFunc(_leafNodeScalarsArray[i]);

        return leafNodeScalarsArray;
    }

    /// <summary>
    /// Determines whether this object is empty.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsEmpty()
    {
        return _leafNodeIDsList.Count == 0;
    }

    /// <summary>
    /// Gets the min index.
    /// </summary>
    /// <returns>The min index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong GetMinIndex()
    {
        return _leafNodeIDsList.Min();
    }

    /// <summary>
    /// Gets the max index.
    /// </summary>
    /// <returns>The max index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong GetMaxIndex()
    {
        return _leafNodeIDsList.Max();
    }

    /// <summary>
    /// Gets the empty indices.
    /// </summary>
    /// <param name="maxCount">The max count.</param>
    /// <returns>The empty indices.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<ulong> GetEmptyIndices(ulong maxCount)
    {
        return maxCount.GetRange().Except(_leafNodeIDsList);
    }

    /// <summary>
    /// Gets the copy.
    /// </summary>
    /// <returns>The copy.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorBinaryTrie GetCopy()
    {
        return GetTreeCopy();
    }

    /// <summary>
    /// Gets the permutation.
    /// </summary>
    /// <param name="indexMapping">The index mapping.</param>
    /// <returns>The permutation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorBinaryTrie GetPermutation(Func<ulong, ulong> indexMapping)
    {
        return new GaMultivectorBinaryTrie(
            TreeDepth,
            _leafNodeIDsList.Select(indexMapping).ToArray(),
            _leafNodeScalarsArray
        );
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="valueMapping">The value mapping.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorBinaryTrie MapScalars(Func<double, double> valueMapping)
    {
        return new GaMultivectorBinaryTrie(
            TreeDepth,
            _internalNodesList,
            _leafNodeIDsList,
            _leafNodeScalarsArray.Select(valueMapping).ToArray()
        );
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="indexScalarMapping">The index scalar mapping.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    public GaMultivectorBinaryTrie MapScalars(Func<ulong, double, double> indexScalarMapping)
    {
        var leafNodeScalarsArray = new double[_leafNodeScalarsArray.Length];

        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
        {
            leafNodeScalarsArray[i] = indexScalarMapping(
                _leafNodeIDsList[i],
                _leafNodeScalarsArray[i]
            );
        }

        return new GaMultivectorBinaryTrie(
            TreeDepth,
            _internalNodesList,
            _leafNodeIDsList,
            leafNodeScalarsArray
        );
    }

    /// <summary>
    /// Filters by index.
    /// </summary>
    /// <param name="indexFilter">The index filter.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    public GaMultivectorBinaryTrie FilterByIndex(Func<ulong, bool> indexFilter)
    {
        var leafNodeIDsList = new List<ulong>();
        var leafNodeScalarsList = new List<double>();

        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
        {
            var id = _leafNodeIDsList[i];

            if (!indexFilter(id)) continue;

            leafNodeIDsList.Add(id);
            leafNodeScalarsList.Add(_leafNodeScalarsArray[i]);
        }

        return new GaMultivectorBinaryTrie(
            TreeDepth,
            leafNodeIDsList,
            leafNodeScalarsList
        );
    }

    /// <summary>
    /// Filters by index scalar.
    /// </summary>
    /// <param name="indexScalarFilter">The index scalar filter.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    public GaMultivectorBinaryTrie FilterByIndexScalar(Func<ulong, double, bool> indexScalarFilter)
    {
        var leafNodeIDsList = new List<ulong>();
        var leafNodeScalarsList = new List<double>();

        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
        {
            var id = _leafNodeIDsList[i];
            var value = _leafNodeScalarsArray[i];

            if (!indexScalarFilter(id, value)) continue;

            leafNodeIDsList.Add(id);
            leafNodeScalarsList.Add(value);
        }

        return new GaMultivectorBinaryTrie(
            TreeDepth,
            leafNodeIDsList,
            leafNodeScalarsList
        );
    }

    /// <summary>
    /// Filters by scalar.
    /// </summary>
    /// <param name="valueFilter">The value filter.</param>
    /// <returns>The resulting GA multivector binary trie.</returns>
    public GaMultivectorBinaryTrie FilterByScalar(Func<double, bool> valueFilter)
    {
        var leafNodeIDsList = new List<ulong>();
        var leafNodeScalarsList = new List<double>();

        for (var i = 0; i < _leafNodeScalarsArray.Length; i++)
        {
            var value = _leafNodeScalarsArray[i];

            if (!valueFilter(value)) continue;

            leafNodeIDsList.Add(_leafNodeIDsList[i]);
            leafNodeScalarsList.Add(value);
        }

        return new GaMultivectorBinaryTrie(
            TreeDepth,
            leafNodeIDsList,
            leafNodeScalarsList
        );
    }
        
    /// <summary>
    /// Gets the tree copy.
    /// </summary>
    /// <returns>The tree copy.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorBinaryTrie GetTreeCopy()
    {
        return new GaMultivectorBinaryTrie(
            TreeDepth,
            _internalNodesList,
            _leafNodeIDsList,
            _leafNodeScalarsArray
        );
    }

    /// <summary>
    /// Gets the tree copy.
    /// </summary>
    /// <param name="leafNodeScalarsArray">The leaf node scalars array.</param>
    /// <returns>The tree copy.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorBinaryTrie GetTreeCopy(double[] leafNodeScalarsArray)
    {
        if (leafNodeScalarsArray.Length != _leafNodeScalarsArray.Length)
            throw new InvalidOperationException();

        return new GaMultivectorBinaryTrie(
            TreeDepth,
            _internalNodesList,
            _leafNodeIDsList,
            leafNodeScalarsArray
        );
    }


    /// <summary>
    /// Gets the index scalar records.
    /// </summary>
    /// <returns>The index scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<ulong, double>> GetIndexScalarRecords()
    {
        for (var i = 0; i < Count; i++)
            yield return new Tuple<ulong, double>(
                _leafNodeIDsList[i], 
                _leafNodeScalarsArray[i]
            );
    }
        

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<double> GetEnumerator()
    {
        for (var i = 0UL; i < GaSpaceDimensions; i++)
            yield return this[i];
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }

    /// <inheritdoc />
    public override string ToString()
    {
        var composer = new StringBuilder();

        var stack = new Stack<Pair<int>>();
        stack.Push(new Pair<int>(TreeDepth, 0));

        while (stack.Count > 0)
        {
            var (treeDepth, index) = stack.Pop();
            var prefixText = "".PadLeft(2 * (TreeDepth - treeDepth));

            if (treeDepth == 0)
            {
                var leafNodeId = _leafNodeIDsList[index];
                var leafNodeScalar = _leafNodeScalarsArray[index];

                composer
                    .AppendLine($"{prefixText}Leaf <Index = {index}, ID = {leafNodeId}, Scalar = {leafNodeScalar}>");

                continue;
            }

            composer
                .AppendLine($"{prefixText}Node <Index = {index}>");

            var (childNodeIndex0, childNodeIndex1) = _internalNodesList[index];

            if (childNodeIndex1 >= 0)
                stack.Push(
                    new Pair<int>(treeDepth - 1, childNodeIndex1)
                );

            if (childNodeIndex0 >= 0)
                stack.Push(
                    new Pair<int>(treeDepth - 1, childNodeIndex0)
                );
        }

        return composer.ToString();
    }
        
}