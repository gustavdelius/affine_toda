"""Rebuild the Part IX proofs and check the reported axioms.

Run with 'lake env python3 ../../code/check_toda_lean.py' from lean/toda_lattice,
or use a Lean 4.36.0 environment with the pinned dependencies on LEAN_PATH.
"""
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1] / "lean" / "toda_lattice"
MODULES = """Gas Sites Cylinder TodaLattice Exit Newton LatticeNewton Walk
NewtonBound Chain Orders Tail Kernel Scale Nearest CylinderIntegral
Integrability MilestoneII
Majorant Cells CellIntegral Series Convergence Distinct Species
Mesh MeshBound Continuum Correlations Bins Grid SmallCoupling
Vitali Moments ClusterMoment Window Overlap ScaleIntegral Nested
Cesaro Peripheral Vacuum Transfer Symmetry Normalization
Resolvent DirichletMode ModeBounds Cosine FourierGreen FoldModes LowModes TimeTail SpaceTail
MetricTail GreenLog ContinuumMode Truncation ModeLimit GreenLimit FiniteVolume PositiveTerms WickSeries
Units Tightness WallModes WallGreen WallImage ModeLower DiagonalMode DiagonalSum DiagonalGreen
Gradient LowDifference LowerBand OffDiagonal BallExit Profile LocalLower SpreadLower BallOverlap BallGreen UnitError UnitMajorant
OrderAverage OrderedLink AverageIntegral OrderScores NeighbourGain GainIntegral GainScale NthIntegral NthRadius RadiusRegular NthNeighbour
Contraction SignedMerge SignedStep SignedBound WallTriangle PairScale ChargeBudget BlockEnergy SignedMajorant
UnitRadii SiteUnits LinkScore CloseGain ScoreBudget WeightedOrders
OrderedMoment UniformCluster CollapseGap FiniteGap WideWindow TodaWindow
ConeRadius ConeOrder PlanePair TraceBound PositivePair MajorVector PairVacuum Wave Waves WeakKernel Parity ParityPair TodaTransfer
Threshold Existence Minimum
Density VolumeLaw GaussianLaw SliceEnergy SliceRatio
NuclearTrace DiagonalTrace OpenChain TraceCycle PeriodicTrace CyclicTrace
LongWord RootThreshold AffineData ShellPack ShellMetric ShellGreen ShellWeight ShellCount ShellXi CollapseWord Divergence
Reflection Twist BoundaryForm
TimeReflection Relabel Words ReflectedLimit Pivots GramFactor GramSpace GramSpan Reconstruction
Translation Operator Dynamics Generator Period VacuumLimit Blocks KreinLimit Thermal SemigroupVacuum CommonVacuum EvolutionVacuum Orbit Hamiltonian Primitive DualGraph KreinGenerator
AbsKernel SignedGas SignedLimit PositiveTrace NormGas StableSteps RadiusOrder FreeOrder RadiusBounds
CompactLevels OuterCircle Persist BlockRadius SpectralLimit NormVacuum WickBlocks WickLimit
GridEvolution GridOrbit GridVacuum Collective GridWick
PhaseGas OverlapOrder PhaseOrder TwistGas DiscHalf BoundedMul AnalyticStep DiscStep DiscRescale ShortTime
CompactTail CompactEnd WickCompact FreeFraction LiftZero PositiveTimes RefiningRows WeakVacuum WickHamiltonian
SineModes SineBasis SineRates ModeGaussian RowAction GroundForm PacketAction VertexTotal PacketTotal CoherentRow OccupationSum GramIsometry FockVectors FockRow FockNorm FockTrace HeatProduct FreeHeat
PadModes NestedModes CommonRows CommonSign RowPowers OccupationEnergy StrongModes FreeContinuity ModeCutoff FreeSmoothing ModeReconstruction TimeSamples TimeClusters TimeLimit TightToda SubsequenceToda
DiscOrders CoherentTests ActivityTests TestSelection OrderCriterion ModePeak FullModes ExactHeat HeatLogs HeatLimit FreeTests FreeTestLimit OrderZero OrderHamiltonian FreeEvolution ChargeShift SlabWeights SlabMatrix HalfInsertion SlabDeriv SlabOrders SlabCoefficient SlabQuadrature SlabDominated SlabCriterion
ImageBound ImageLimit CycleMode SineResolution SpatialGreen CycleImages ImageIdentity DeltaLimit ShiftCov ShiftLimit ImageWick
SlabTimes SlabChange SlabExpansion RowCount OrderedSum BlankLog WickDensity IntervalSum EndpointBound RatioBound IntervalCriterion IntervalSites SiteGaps EndLimit VacuumValue EndSource InteriorLimit PeriodicValue IntervalPoint DensityLimit Interleave FullHamiltonian""".split()
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def check(target, *options):
    result = subprocess.run(
        ["lean", "-DwarningAsError=true", *options, target + ".lean"],
        cwd=ROOT, capture_output=True, text=True, check=False
    )
    if result.returncode:
        print("FAIL", target, result.stdout, result.stderr)
        raise SystemExit(1)
    return result.stdout


def audit(target, record):
    actual = check(target)
    names = re.findall(r"^#print axioms (\S+)", (ROOT / (target + ".lean")).read_text(), re.M)
    rows = re.findall(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", actual, re.M)
    if (not names or [name for name, _ in rows] != names
            or any(set(deps.split(", ")) - ALLOWED for _, deps in rows)
            or actual != (ROOT / record).read_text()):
        print("FAIL", target, actual)
        raise SystemExit(1)
    print("PASS", target, len(names), "declarations")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        os.environ["LEAN_PATH"] = os.pathsep.join([tmp, os.environ.get("LEAN_PATH", "")])
        for module in MODULES:
            check(module, "-o", str(Path(tmp) / (module + ".olean")))
            print("PASS", module, flush=True)
        audit("Audit", "audit.txt")
        audit("AuditII", "audit-II.txt")
        audit("AuditLimit", "audit-limit.txt")
        audit("AuditWindow", "audit-window.txt")
        audit("AuditTransfer", "audit-transfer.txt")
        audit("AuditGreen", "audit-green.txt")
        audit("AuditWall", "audit-wall.txt")
        audit("AuditUnit", "audit-unit.txt")
        audit("AuditNth", "audit-nth.txt")
        audit("AuditSigned", "audit-signed.txt")
        audit("AuditOrders", "audit-orders.txt")
        audit("AuditCollapse", "audit-collapse.txt")
        audit("AuditKrein", "audit-krein.txt")
        audit("AuditUV", "audit-uv.txt")
        audit("AuditTrace", "audit-trace.txt")
        audit("AuditSharp", "audit-sharp.txt")
        audit("AuditReflection", "audit-reflection.txt")
        audit("AuditReconstruction", "audit-reconstruction.txt")
        audit("AuditDynamics", "audit-dynamics.txt")
        audit("AuditStability", "audit-stability.txt")
        audit("AuditSpectrum", "audit-spectrum.txt")
        audit("AuditGrid", "audit-grid.txt")
        audit("AuditShort", "audit-short.txt")
        audit("AuditWeak", "audit-weak.txt")
        audit("AuditFreeModes", "audit-freemodes.txt")
        audit("AuditCommon", "audit-common.txt")
        audit("AuditUniqueness", "audit-uniqueness.txt")
        audit("AuditImages", "audit-images.txt")
        audit("AuditInterval", "audit-interval.txt")
