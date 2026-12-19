using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Stacks;

namespace NuGA.NET.GeometricAlgebra.GuidedBinaryTraversal;

/// <summary>
/// Represents a GA guided binary traversal multivector products binary trie stack.
/// </summary>
public sealed class GaGbtMultivectorProductsBinaryTrieStack
{
    //public static GaGbtProductsStack2 Create(XGaMultivector mv1, XGaMultivector mv2)
    //{
    //    var basisSet = mv1.BasisSet;

    //    var treeDepth = (int) basisSet.VSpaceDimensions;

    //    var capacity = (treeDepth + 1) * (treeDepth + 1);
            
    //    var stack1 = mv1.CreateGbtStack(capacity);
    //    var stack2 = mv2.CreateGbtStack(capacity);

    //    return new GaGbtProductsStack2(stack1, stack2);
    //}

    /// <summary>
    /// Array containing node tree depth information in this stack
    /// </summary>
    private int[] TreeDepthArray { get; }

    /// <summary>
    /// Maximum number of nodes that can be stored in this stack
    /// </summary>
    public int Capacity { get; }

    /// <summary>
    /// Number of nodes currently stored in this stack
    /// </summary>
    public int Count
        => TosIndex + 1;

    /// <summary>
    /// True if this stack is empty
    /// </summary>
    public bool IsEmpty
        => TosIndex < 0;

    /// <summary>
    /// Top-of-stack node is a leaf node
    /// </summary>
    public bool TosIsLeaf
        => TosTreeDepth == 0;

    /// <summary>
    /// Top-of-stack node is a leaf parent internal node
    /// </summary>
    public bool TosIsLeafParent
        => TosTreeDepth == 1;

    /// <summary>
    /// Top-of-stack node is an internal node
    /// </summary>
    public bool TosIsInternal
        => TosTreeDepth > 0;

    /// <summary>
    /// Top-of-stack node index
    /// </summary>
    public int TosIndex { get; private set; }

    /// <summary>
    /// Top-of-stack node tree depth
    /// </summary>
    public int TosTreeDepth { get; private set; }

    /// <summary>
    /// Gets the root tree depth.
    /// </summary>
    public int RootTreeDepth { get; }

    /// <summary>
    /// Gets the tos id 1.
    /// </summary>
    public IndexSet TosId1
        => MultivectorStack1.TosId;

    /// <summary>
    /// Gets the tos id 2.
    /// </summary>
    public IndexSet TosId2
        => MultivectorStack2.TosId;

    /// <summary>
    /// Gets the tos child id 10.
    /// </summary>
    public IndexSet TosChildId10
        => MultivectorStack1.TosChildId0;

    /// <summary>
    /// Gets the tos child id 11.
    /// </summary>
    public IndexSet TosChildId11
        => MultivectorStack1.TosChildId1;

    /// <summary>
    /// Gets the tos child id 20.
    /// </summary>
    public IndexSet TosChildId20
        => MultivectorStack2.TosChildId0;

    /// <summary>
    /// Gets the tos child id 21.
    /// </summary>
    public IndexSet TosChildId21
        => MultivectorStack2.TosChildId1;

    /// <summary>
    /// Gets the root id 1.
    /// </summary>
    public IndexSet RootId1 
        => MultivectorStack1.RootId;

    /// <summary>
    /// Gets the root id 2.
    /// </summary>
    public IndexSet RootId2 
        => MultivectorStack2.RootId;

    /// <summary>
    /// Gets the multivector stack 1.
    /// </summary>
    public GaGbtMultivectorBinaryTrieStack MultivectorStack1 { get; }

    /// <summary>
    /// Gets the multivector stack 2.
    /// </summary>
    public GaGbtMultivectorBinaryTrieStack MultivectorStack2 { get; }

    /// <summary>
    /// Gets the basis set.
    /// </summary>
    public XGaFloat64Processor BasisSet 
        => MultivectorStack1.BasisSet;
        
    /// <summary>
    /// Gets the tos value 1.
    /// </summary>
    public double TosValue1 
        => MultivectorStack1.TosScalar;

    /// <summary>
    /// Gets the tos value 2.
    /// </summary>
    public double TosValue2 
        => MultivectorStack2.TosScalar;

    /// <summary>
    /// Gets a value indicating whether tos is non zero op holds.
    /// </summary>
    public bool TosIsNonZeroOp
        => TosId1.OpIsNonZero(TosId2);

    /// <summary>
    /// Gets a value indicating whether tos is non zero Euclidean scalar product holds.
    /// </summary>
    public bool TosIsNonZeroESp
        => TosId1.ESpIsNonZero(TosId2);

    /// <summary>
    /// Gets a value indicating whether tos is non zero Euclidean left contraction holds.
    /// </summary>
    public bool TosIsNonZeroELcp
        => TosId1.ELcpIsNonZero(TosId2);

    /// <summary>
    /// Gets a value indicating whether tos is non zero Euclidean right contraction holds.
    /// </summary>
    public bool TosIsNonZeroERcp
        => TosId1.ERcpIsNonZero(TosId2);

    /// <summary>
    /// Gets a value indicating whether tos is non zero Euclidean fat-dot product holds.
    /// </summary>
    public bool TosIsNonZeroEFdp
        => TosId1.EFdpIsNonZero(TosId2);

    /// <summary>
    /// Gets a value indicating whether tos is non zero Euclidean Hestenes inner product holds.
    /// </summary>
    public bool TosIsNonZeroEHip
        => TosId1.EHipIsNonZero(TosId2);

    /// <summary>
    /// Gets a value indicating whether tos is non zero Euclidean anti-commutator product holds.
    /// </summary>
    public bool TosIsNonZeroEAcp
        => TosId1.EAcpIsNonZero(TosId2);

    /// <summary>
    /// Gets a value indicating whether tos is non zero Euclidean commutator product holds.
    /// </summary>
    public bool TosIsNonZeroECp
        => TosId1.ECpIsNonZero(TosId2);

    /// <summary>
    /// Gets the tos child id xor 00.
    /// </summary>
    public IndexSet TosChildIdXor00
        => MultivectorStack1.TosChildId0 ^ MultivectorStack2.TosChildId0;

    /// <summary>
    /// Gets the tos child id xor 10.
    /// </summary>
    public IndexSet TosChildIdXor10
        => MultivectorStack1.TosChildId1 ^ MultivectorStack2.TosChildId0;

    /// <summary>
    /// Gets the tos child id xor 01.
    /// </summary>
    public IndexSet TosChildIdXor01
        => MultivectorStack1.TosChildId0 ^ MultivectorStack2.TosChildId1;

    /// <summary>
    /// Gets the tos child id xor 11.
    /// </summary>
    public IndexSet TosChildIdXor11
        => MultivectorStack1.TosChildId1 ^ MultivectorStack2.TosChildId1;

    /// <summary>
    /// Gets the tos child id xor grade 00.
    /// </summary>
    public int TosChildIdXorGrade00
        => TosChildIdXor00.Grade();

    /// <summary>
    /// Gets the tos child id xor grade 10.
    /// </summary>
    public int TosChildIdXorGrade10
        => TosChildIdXor10.Grade();

    /// <summary>
    /// Gets the tos child id xor grade 01.
    /// </summary>
    public int TosChildIdXorGrade01
        => TosChildIdXor01.Grade();

    /// <summary>
    /// Gets the tos child id xor grade 11.
    /// </summary>
    public int TosChildIdXorGrade11
        => TosChildIdXor11.Grade();

        
    /// <summary>
    /// Initializes a new instance of the <c>GaGbtMultivectorProductsBinaryTrieStack</c> type.
    /// </summary>
    /// <param name="stack1">The first stack.</param>
    /// <param name="stack2">The second stack.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal GaGbtMultivectorProductsBinaryTrieStack(GaGbtMultivectorBinaryTrieStack stack1, GaGbtMultivectorBinaryTrieStack stack2) 
    {
        Debug.Assert(stack1.RootTreeDepth > 0);

        Debug.Assert(
            stack1.Capacity == stack2.Capacity &&
            stack1.RootTreeDepth == stack2.RootTreeDepth
        );

        Capacity = stack1.Capacity;

        TreeDepthArray = new int[Capacity];

        TosIndex = -1;
        RootTreeDepth = stack1.RootTreeDepth;
            
        MultivectorStack1 = stack1;
        MultivectorStack2 = stack2;
    }


    /// <summary>
    /// Pushes the root data.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void PushRootData()
    {
        TosIndex = 0;

        TreeDepthArray[TosIndex] = RootTreeDepth;

        MultivectorStack1.PushRootData();
        MultivectorStack2.PushRootData();
    }

    /// <summary>
    /// Pops the node data.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void PopNodeData()
    {
        MultivectorStack1.PopNodeData();
        MultivectorStack2.PopNodeData();

        TosTreeDepth = TreeDepthArray[TosIndex];

        //Console.Out.WriteLine($"depth:{TosTreeDepth}, id1: {TosId1}, id2: {TosId2}");

        TosIndex--;
    }
        
    /// <summary>
    /// Computes the tos has child 10.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TosHasChild10()
    {
        return MultivectorStack1.TosHasChild(0);
    }

    /// <summary>
    /// Computes the tos has child 11.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TosHasChild11()
    {
        return MultivectorStack1.TosHasChild(1);
    }

    /// <summary>
    /// Computes the tos has child 20.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TosHasChild20()
    {
        return MultivectorStack2.TosHasChild(0);
    }

    /// <summary>
    /// Computes the tos has child 21.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TosHasChild21()
    {
        return MultivectorStack2.TosHasChild(1);
    }

    /// <summary>
    /// Computes the tos has child pattern.
    /// </summary>
    /// <returns>The resulting int.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int TosHasChildPattern()
    {
        var hasChild10 = MultivectorStack1.TosHasChild(0);
        var hasChild11 = MultivectorStack1.TosHasChild(1);

        var hasChild20 = MultivectorStack2.TosHasChild(0);
        var hasChild21 = MultivectorStack2.TosHasChild(1);

        var pattern = 0;
        if (hasChild10)
        {
            if (hasChild20) pattern |= 1;
            if (hasChild21) pattern |= 2;
        }

        if (hasChild11)
        {
            if (hasChild20) pattern |= 4;
            if (hasChild21) pattern |= 8;
        }

        return pattern;
    }

    /// <summary>
    /// Computes the tos has child pattern.
    /// </summary>
    /// <param name="selectionMask">The selection mask.</param>
    /// <returns>The resulting int.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int TosHasChildPattern(int selectionMask)
    {
        var hasChild10 = MultivectorStack1.TosHasChild(0);
        var hasChild11 = MultivectorStack1.TosHasChild(1);

        var hasChild20 = MultivectorStack2.TosHasChild(0);
        var hasChild21 = MultivectorStack2.TosHasChild(1);

        var pattern = 0;
        if (hasChild10)
        {
            if (hasChild20) pattern |= 1;
            if (hasChild21) pattern |= 2;
        }

        if (hasChild11)
        {
            if (hasChild20) pattern |= 4;
            if (hasChild21) pattern |= 8;
        }

        return pattern & selectionMask;
    }

    /// <summary>
    /// Pushes the data of children.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void PushDataOfChildren()
    {
        var selectionPattern = 
            TosHasChildPattern();

        if ((selectionPattern & 1) != 0) 
            PushDataOfChild(0);

        if ((selectionPattern & 2) != 0) 
            PushDataOfChild(1);

        if ((selectionPattern & 4) != 0) 
            PushDataOfChild(2);

        if ((selectionPattern & 8) != 0) 
            PushDataOfChild(3);
    }

    /// <summary>
    /// Pushes the data of children.
    /// </summary>
    /// <param name="selectionMask">The selection mask.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void PushDataOfChildren(int selectionMask)
    {
        var selectionPattern = 
            TosHasChildPattern(selectionMask);

        if ((selectionPattern & 1) != 0) 
            PushDataOfChild(0);

        if ((selectionPattern & 2) != 0) 
            PushDataOfChild(1);

        if ((selectionPattern & 4) != 0) 
            PushDataOfChild(2);

        if ((selectionPattern & 8) != 0) 
            PushDataOfChild(3);
    }

    /// <summary>
    /// Pushes the data of child.
    /// </summary>
    /// <param name="childIndex">The child index.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void PushDataOfChild(int childIndex)
    {
        TosIndex++;
        TreeDepthArray[TosIndex] = TosTreeDepth - 1;

        MultivectorStack1.PushDataOfChild(childIndex & 1);
        MultivectorStack2.PushDataOfChild((childIndex >> 1) & 1);
    }

    /// <summary>
    /// Computes the tos child may contain grade 1.
    /// </summary>
    /// <param name="childGrade">The child grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TosChildMayContainGrade1(int childGrade)
    {
        return
            (TosTreeDepth > 1 && childGrade <= 1) ||
            (TosTreeDepth == 1 && childGrade == 1);
    }

    /// <summary>
    /// Computes the tos child may contain grade.
    /// </summary>
    /// <param name="childGrade">The child grade.</param>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TosChildMayContainGrade(int childGrade, uint grade)
    {
        return
            (TosTreeDepth > 1 && childGrade <= grade) ||
            (TosTreeDepth == 1 && childGrade == grade);
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private Tuple<IndexSet, double> TosGetEGpIdScalarPair()
    {
        var id1 = TosId1;
        var id2 = TosId2;

        var basisBladeSignature = 
            id1.EGpSign(id2);

        var id = id1 ^ id2;
        var scalar = basisBladeSignature * TosValue1 * TosValue2;

        //Console.Out.WriteLine($"id1: {id1}, id2: {id2}, value: {value}");

        return new Tuple<IndexSet, double>(id, scalar);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private Tuple<IndexSet, double> TosGetGpIdScalarPair(int basisBladeSignature)
    {
        Debug.Assert(basisBladeSignature is 1 or -1);

        var id1 = TosId1;
        var id2 = TosId2;

        basisBladeSignature *= id1.EGpSign(id2);

        var id = id1 ^ id2;
        var scalar = basisBladeSignature * TosValue1 * TosValue2;

        return new Tuple<IndexSet, double>(id, scalar);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private double TosGetEGpScalar()
    {
        var basisBladeSignature = 
            TosId1.EGpSign(TosId2);

        return basisBladeSignature * TosValue1 * TosValue2;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private double TosGetGpScalar(int basisBladeSignature)
    {
        Debug.Assert(basisBladeSignature is 1 or -1);

        basisBladeSignature *= TosId1.EGpSign(TosId2);

        return basisBladeSignature * TosValue1 * TosValue2;
    }


    /// <summary>
    /// Gets the op id scalar records.
    /// </summary>
    /// <returns>The op id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetOpIdScalarRecords()
    {
        PushRootData();

        while (!IsEmpty)
        {
            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetEGpIdScalarPair();

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20) PushDataOfChild(0);
                if (hasChild21) PushDataOfChild(2);
            }

            if (hasChild11)
            {
                if (hasChild20) PushDataOfChild(1);
            }
        }
    }

    /// <summary>
    /// Gets the Euclidean geometric product id scalar records.
    /// </summary>
    /// <returns>The Euclidean geometric product id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetEGpIdScalarRecords()
    {
        PushRootData();

        while (!IsEmpty)
        {
            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetEGpIdScalarPair();

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20) PushDataOfChild(0);
                if (hasChild21) PushDataOfChild(2);
            }

            if (hasChild11)
            {
                if (hasChild20) PushDataOfChild(1);
                if (hasChild21) PushDataOfChild(3);
            }
        }
    }

    /// <summary>
    /// Gets the Euclidean scalar product id scalar records.
    /// </summary>
    /// <returns>The Euclidean scalar product id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetESpIdScalarRecords()
    {
        PushRootData();

        while (!IsEmpty)
        {
            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetEGpIdScalarPair();

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20) PushDataOfChild(0);
            }

            if (hasChild11)
            {
                if (hasChild21) PushDataOfChild(3);
            }
        }
    }
        
    /// <summary>
    /// Gets the Euclidean scalar product scalars.
    /// </summary>
    /// <returns>The Euclidean scalar product scalars.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<double> GetESpScalars()
    {
        PushRootData();

        while (!IsEmpty)
        {
            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetEGpScalar();

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20) PushDataOfChild(0);
            }

            if (hasChild11)
            {
                if (hasChild21) PushDataOfChild(3);
            }
        }
    }

    /// <summary>
    /// Gets the Euclidean left contraction id scalar records.
    /// </summary>
    /// <returns>The Euclidean left contraction id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetELcpIdScalarRecords()
    {
        PushRootData();

        while (!IsEmpty)
        {
            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetEGpIdScalarPair();

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20) PushDataOfChild(0);
                if (hasChild21) PushDataOfChild(2);
            }

            if (hasChild11)
            {
                if (hasChild21) PushDataOfChild(3);
            }
        }
    }

    /// <summary>
    /// Gets the Euclidean right contraction id scalar records.
    /// </summary>
    /// <returns>The Euclidean right contraction id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetERcpIdScalarRecords()
    {
        PushRootData();

        while (!IsEmpty)
        {
            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetEGpIdScalarPair();

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20) PushDataOfChild(0);
            }

            if (hasChild11)
            {
                if (hasChild20) PushDataOfChild(1);
                if (hasChild21) PushDataOfChild(3);
            }
        }
    }

    /// <summary>
    /// Gets the Euclidean fat-dot product id scalar records.
    /// </summary>
    /// <returns>The Euclidean fat-dot product id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetEFdpIdScalarRecords()
    {
        PushRootData();

        while (!IsEmpty)
        {
            PopNodeData();

            if (TosIsLeaf)
            {
                if (TosIsNonZeroEFdp)
                    yield return TosGetEGpIdScalarPair();

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20) PushDataOfChild(0);
                if (hasChild21) PushDataOfChild(2);
            }

            if (hasChild11)
            {
                if (hasChild20) PushDataOfChild(1);
                if (hasChild21) PushDataOfChild(3);
            }
        }
    }

    /// <summary>
    /// Gets the Euclidean Hestenes inner product id scalar records.
    /// </summary>
    /// <returns>The Euclidean Hestenes inner product id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetEHipIdScalarRecords()
    {
        PushRootData();

        while (!IsEmpty)
        {
            PopNodeData();

            if (TosIsLeaf)
            {
                if (TosIsNonZeroEHip)
                    yield return TosGetEGpIdScalarPair();

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20) PushDataOfChild(0);
                if (hasChild21) PushDataOfChild(2);
            }

            if (hasChild11)
            {
                if (hasChild20) PushDataOfChild(1);
                if (hasChild21) PushDataOfChild(3);
            }
        }
    }

    /// <summary>
    /// Gets the Euclidean anti-commutator product id scalar records.
    /// </summary>
    /// <returns>The Euclidean anti-commutator product id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetEAcpIdScalarRecords()
    {
        PushRootData();

        while (!IsEmpty)
        {
            PopNodeData();

            if (TosIsLeaf)
            {
                if (TosIsNonZeroEAcp)
                    yield return TosGetEGpIdScalarPair();

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20) PushDataOfChild(0);
                if (hasChild21) PushDataOfChild(2);
            }

            if (hasChild11)
            {
                if (hasChild20) PushDataOfChild(1);
                if (hasChild21) PushDataOfChild(3);
            }
        }
    }

    /// <summary>
    /// Gets the Euclidean commutator product id scalar records.
    /// </summary>
    /// <returns>The Euclidean commutator product id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetECpIdScalarRecords()
    {
        PushRootData();

        while (!IsEmpty)
        {
            PopNodeData();

            if (TosIsLeaf)
            {
                if (TosIsNonZeroECp)
                    yield return TosGetEGpIdScalarPair();

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20) PushDataOfChild(0);
                if (hasChild21) PushDataOfChild(2);
            }

            if (hasChild11)
            {
                if (hasChild20) PushDataOfChild(1);
                if (hasChild21) PushDataOfChild(3);
            }
        }
    }


    /// <summary>
    /// Gets the gp id scalar records.
    /// </summary>
    /// <returns>The gp id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetGpIdScalarRecords()
    {
        PushRootData();

        var metricStack = new FixedStack<int>(Capacity);
        metricStack.Push(1);

        while (!IsEmpty)
        {
            var basisBladeSignature = metricStack.Pop();

            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetGpIdScalarPair(basisBladeSignature);

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20)
                {
                    PushDataOfChild(0);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    PushDataOfChild(2);
                    metricStack.Push(basisBladeSignature);
                }
            }

            if (hasChild11)
            {
                if (hasChild20)
                {
                    PushDataOfChild(1);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    var basisVectorSignature = 
                        BasisSet.Signature(TosTreeDepth - 1);

                    if (basisVectorSignature.IsNotZero)
                    {
                        PushDataOfChild(3);
                        metricStack.Push(basisBladeSignature * basisVectorSignature);
                    }
                }
            }
        }
    }

    /// <summary>
    /// Gets the sp id scalar records.
    /// </summary>
    /// <returns>The sp id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetSpIdScalarRecords()
    {
        PushRootData();

        var metricStack = new FixedStack<int>(Capacity);
        metricStack.Push(1);

        while (!IsEmpty)
        {
            var basisBladeSignature = metricStack.Pop();

            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetGpIdScalarPair(basisBladeSignature);

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20)
                {
                    PushDataOfChild(0);
                    metricStack.Push(basisBladeSignature);
                }
            }

            if (hasChild11)
            {
                if (hasChild21)
                {
                    var basisVectorSignature =
                        BasisSet.Signature(TosTreeDepth - 1);

                    if (basisVectorSignature.IsNotZero)
                    {
                        PushDataOfChild(3);
                        metricStack.Push(basisBladeSignature * basisVectorSignature);
                    }
                }
            }
        }
    }

    /// <summary>
    /// Gets the scalar product scalars.
    /// </summary>
    /// <returns>The scalar product scalars.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<double> GetSpScalars()
    {
        PushRootData();

        var metricStack = new FixedStack<int>(Capacity);
        metricStack.Push(1);

        while (!IsEmpty)
        {
            var basisBladeSignature = metricStack.Pop();

            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetGpScalar(basisBladeSignature);

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20)
                {
                    PushDataOfChild(0);
                    metricStack.Push(basisBladeSignature);
                }
            }

            if (hasChild11)
            {
                if (hasChild21)
                {
                    var basisVectorSignature =
                        BasisSet.Signature(TosTreeDepth - 1);

                    if (basisVectorSignature.IsNotZero)
                    {
                        PushDataOfChild(3);
                        metricStack.Push(basisBladeSignature * basisVectorSignature);
                    }
                }
            }
        }
    }

    /// <summary>
    /// Gets the lcp id scalar records.
    /// </summary>
    /// <returns>The lcp id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetLcpIdScalarRecords()
    {
        PushRootData();

        var metricStack = new FixedStack<int>(Capacity);
        metricStack.Push(1);

        while (!IsEmpty)
        {
            var basisBladeSignature = metricStack.Pop();

            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetGpIdScalarPair(basisBladeSignature);

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20)
                {
                    PushDataOfChild(0);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    PushDataOfChild(2);
                    metricStack.Push(basisBladeSignature);
                }
            }

            if (hasChild11)
            {
                if (hasChild21)
                {
                    var basisVectorSignature =
                        BasisSet.Signature(TosTreeDepth - 1);

                    if (basisVectorSignature.IsNotZero)
                    {
                        PushDataOfChild(3);
                        metricStack.Push(basisBladeSignature * basisVectorSignature);
                    }
                }
            }
        }
    }

    /// <summary>
    /// Gets the rcp id scalar records.
    /// </summary>
    /// <returns>The rcp id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetRcpIdScalarRecords()
    {
        PushRootData();

        var metricStack = new FixedStack<int>(Capacity);
        metricStack.Push(1);

        while (!IsEmpty)
        {
            var basisBladeSignature = metricStack.Pop();

            PopNodeData();

            if (TosIsLeaf)
            {
                yield return TosGetGpIdScalarPair(basisBladeSignature);

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20)
                {
                    PushDataOfChild(0);
                    metricStack.Push(basisBladeSignature);
                }
            }

            if (hasChild11)
            {
                if (hasChild20)
                {
                    PushDataOfChild(1);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    var basisVectorSignature =
                        BasisSet.Signature(TosTreeDepth - 1);

                    if (basisVectorSignature.IsNotZero)
                    {
                        PushDataOfChild(3);
                        metricStack.Push(basisBladeSignature * basisVectorSignature);
                    }
                }
            }
        }
    }

    /// <summary>
    /// Gets the fdp id scalar records.
    /// </summary>
    /// <returns>The fdp id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetFdpIdScalarRecords()
    {
        PushRootData();

        var metricStack = new FixedStack<int>(Capacity);
        metricStack.Push(1);

        while (!IsEmpty)
        {
            var basisBladeSignature = metricStack.Pop();

            PopNodeData();

            if (TosIsLeaf)
            {
                if (TosIsNonZeroEFdp)
                    yield return TosGetGpIdScalarPair(basisBladeSignature);

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20)
                {
                    PushDataOfChild(0);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    PushDataOfChild(2);
                    metricStack.Push(basisBladeSignature);
                }
            }

            if (hasChild11)
            {
                if (hasChild20)
                {
                    PushDataOfChild(1);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    var basisVectorSignature =
                        BasisSet.Signature(TosTreeDepth - 1);

                    if (basisVectorSignature.IsNotZero)
                    {
                        PushDataOfChild(3);
                        metricStack.Push(basisBladeSignature * basisVectorSignature);
                    }
                }
            }
        }
    }

    /// <summary>
    /// Gets the hip id scalar records.
    /// </summary>
    /// <returns>The hip id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetHipIdScalarRecords()
    {
        PushRootData();

        var metricStack = new FixedStack<int>(Capacity);
        metricStack.Push(1);

        while (!IsEmpty)
        {
            var basisBladeSignature = metricStack.Pop();

            PopNodeData();

            if (TosIsLeaf)
            {
                if (TosIsNonZeroEHip)
                    yield return TosGetGpIdScalarPair(basisBladeSignature);

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20)
                {
                    PushDataOfChild(0);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    PushDataOfChild(2);
                    metricStack.Push(basisBladeSignature);
                }
            }

            if (hasChild11)
            {
                if (hasChild20)
                {
                    PushDataOfChild(1);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    var basisVectorSignature =
                        BasisSet.Signature(TosTreeDepth - 1);

                    if (basisVectorSignature.IsNotZero)
                    {
                        PushDataOfChild(3);
                        metricStack.Push(basisBladeSignature * basisVectorSignature);
                    }
                }
            }
        }
    }

    /// <summary>
    /// Gets the acp id scalar records.
    /// </summary>
    /// <returns>The acp id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetAcpIdScalarRecords()
    {
        PushRootData();

        var metricStack = new FixedStack<int>(Capacity);
        metricStack.Push(1);

        while (!IsEmpty)
        {
            var basisBladeSignature = metricStack.Pop();

            PopNodeData();

            if (TosIsLeaf)
            {
                if (TosIsNonZeroEAcp)
                    yield return TosGetGpIdScalarPair(basisBladeSignature);

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20)
                {
                    PushDataOfChild(0);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    PushDataOfChild(2);
                    metricStack.Push(basisBladeSignature);
                }
            }

            if (hasChild11)
            {
                if (hasChild20)
                {
                    PushDataOfChild(1);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    var basisVectorSignature =
                        BasisSet.Signature(TosTreeDepth - 1);

                    if (basisVectorSignature.IsNotZero)
                    {
                        PushDataOfChild(3);
                        metricStack.Push(basisBladeSignature * basisVectorSignature);
                    }
                }
            }
        }
    }

    /// <summary>
    /// Gets the cp id scalar records.
    /// </summary>
    /// <returns>The cp id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<IndexSet, double>> GetCpIdScalarRecords()
    {
        PushRootData();

        var metricStack = new FixedStack<int>(Capacity);
        metricStack.Push(1);

        while (!IsEmpty)
        {
            var basisBladeSignature = metricStack.Pop();

            PopNodeData();

            if (TosIsLeaf)
            {
                if (TosIsNonZeroECp)
                    yield return TosGetGpIdScalarPair(basisBladeSignature);

                continue;
            }

            var hasChild10 = TosHasChild10();
            var hasChild11 = TosHasChild11();
            var hasChild20 = TosHasChild20();
            var hasChild21 = TosHasChild21();

            if (hasChild10)
            {
                if (hasChild20)
                {
                    PushDataOfChild(0);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    PushDataOfChild(2);
                    metricStack.Push(basisBladeSignature);
                }
            }

            if (hasChild11)
            {
                if (hasChild20)
                {
                    PushDataOfChild(1);
                    metricStack.Push(basisBladeSignature);
                }

                if (hasChild21)
                {
                    var basisVectorSignature =
                        BasisSet.Signature(TosTreeDepth - 1);

                    if (basisVectorSignature.IsNotZero)
                    {
                        PushDataOfChild(3);
                        metricStack.Push(basisBladeSignature * basisVectorSignature);
                    }
                }
            }
        }
    }
}