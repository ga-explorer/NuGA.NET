# Legacy storage structures

`GaMultivectorBinaryTrie`, `GaMultivectorSparseList`, `GaMultivectorArraySparseList` and
`GaBivectorSparseList` are earlier storage experiments (binary tries keyed by basis blade id and
sparse lists). Together with the `GuidedBinaryTraversal` folders (at the namespace root and under
`Generic/Multivectors`) they implement the *guided binary traversal* product algorithm, which walks
two binary tries simultaneously and only visits subtrees that can produce non-zero terms.

The main multivector types do **not** use these structures; they are kept for the samples, the
`CreateGbtStack`/`GetBinaryTree` conversions and benchmarks. New code should use `XGaFloat64Multivector` / `XGaMultivector<T>`.
