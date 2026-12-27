using NuGA.NET.GeometricAlgebra.Validations;
using NuGA.NET.LinearAlgebra.Validations;
using NuGA.NET.QuadraticSpaces.Validations.Subspaces;

namespace NuGA.NET
{
    internal class Program
    {
        static void Main(string[] args)
        {
            // Symmetry-indexed operator theory walkthroughs (see SymmetryOperators/Walkthroughs/README.md).
            // Remove these two lines to run the benchmarks below again.
            SymmetryOperators.Walkthroughs.WalkthroughRunner.Run(args);
            return;

            //EdlMultiPointGeneticOptimizer.Example1();
            //DiagonalCGaValidations.ValidateAll();
            //DiagonalCGaDecoderValidations.ValidateAll();
            //new RealSchurMatrixFunctionsValidator().RunAllValidations();
            // new SparseSkewSymmetricMatrixSchurReductionValidations2().ValidateAll();

            //WittMetricQuadraticValidations.ValidateAll();
            //MatrixExpRobustnessEvaluator.RunEvaluations();
            //RotorPipelineTracer.Trace();
            //NuGA.NET.QuadraticSpaces.Validations.Signals.VectorSignalsEuclideanValidations.ValidateAll("fixtures/signals.json");
            //WittSpaceRobustnessEvaluator.TestEvaluation();
            //WittMetricConverterValidations.ValidateAll();

            // MultiDoubleSelfTest.Run(Console.WriteLine);
                
            const int trials = 100;
            var dimensionList = new[] {2, 3, 4, 5, 6, 7};

            // CanonicalCGaAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // WittCGaAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // CGaImplementationComparisonEvaluator.RunFullComparisons(dimensionList, trials);

            // GrassmannSpaceAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // GrassmannSubspaceAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // GrassmannBivectorAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // GrassmannSimilitudeAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);

            // EuclideanSpaceAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // EuclideanSubspaceAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // EuclideanBivectorAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // EuclideanSimilitudeAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);

            // CanonicalSpaceAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // CanonicalSubspaceAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // CanonicalBivectorAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // CanonicalSimilitudeAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);

            // WittSpaceAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // WittSubspaceAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // WittBivectorAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // WittSimilitudeAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);

            // SylvesterSpaceAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            SylvesterSubspaceAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // SylvesterBivectorAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // SylvesterSimilitudeAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);

            // QuadraticSpacesEuclideanAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // QuadraticSubspacesEuclideanAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // QuadraticBivectorsEuclideanAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // QuadraticSimilitudesEuclideanAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
                
            // QuadraticSpacesWittAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // QuadraticSubspacesWittAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // QuadraticBivectorsWittAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // QuadraticSimilitudesWittAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);

            // GeometricAlgebra and LinearAlgebra, compared with QuadraticSpaces and with 128-bit reference solutions
            // GeometricAlgebraAccuracyEvaluator.RunFullBenchmarks([2, 3, 4, 5, 6], trials);
            // MultivectorAccuracyEvaluator.RunFullBenchmarks([2, 3, 4, 5], trials);
            // ConformalAccuracyEvaluator.RunFullBenchmarks([2, 3, 4], trials);
            // MultivectorCalculusAccuracyEvaluator.RunFullBenchmarks([2, 3, 4], trials);
            // QuadraticSpaces.Validations.Calculus.SpaceCalculusAccuracyEvaluator.RunFullBenchmarks([3, 4, 5], trials);
            // new QuadraticSpaces.Validations.Calculus.GeometryCalculusAccuracyEvaluator(trials).Run(isVerbose: true);
            // QuadraticSpaces.Validations.Filtering.FilterEvaluator.RunFullBenchmarks(trials);
            // QuadraticSpaces.Validations.Outermorphisms.OutermorphismAccuracyEvaluator.RunFullBenchmarks(trials);
            // LinearMapAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // FixedSizeVectorAccuracyEvaluator.RunFullBenchmarks([2, 3, 4], trials);
            // Rotation3DAccuracyEvaluator.RunFullBenchmarks(trials);
            // SpatialGeometryAccuracyEvaluator.RunFullBenchmarks(trials);

            // SpacesAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // SubspacesAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // BivectorsAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);
            // SimilitudesAccuracyEvaluator.RunFullBenchmarks(dimensionList, trials);

            // PseudoEuclideanAccuracyEvaluator.RunFullBenchmarks(
            //     [(10, 0), (0, 10), (7, 3), (3, 7), (5, 5)],
            //     trials
            // );

            //QuadraticSpaceValidations.ValidateAll();
        }
    }
}
