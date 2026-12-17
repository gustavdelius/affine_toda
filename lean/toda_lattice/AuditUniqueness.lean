import DiscOrders
import CoherentTests
import ActivityTests
import TestSelection
import OrderCriterion
import ModePeak
import FullModes
import ExactHeat
import HeatLogs
import HeatLimit
import FreeTests
import FreeTestLimit
import OrderZero
import OrderHamiltonian
import FreeEvolution
import ChargeShift
import SlabWeights
import SlabMatrix
import HalfInsertion
import SlabDeriv
import SlabOrders
import SlabCoefficient
import SlabQuadrature
import SlabDominated
import SlabCriterion

#print axioms Toda.OS.half_series
#print axioms Toda.OS.half_bound
#print axioms Toda.OS.half_limit
#print axioms Toda.Cylinder.Sine.test_widen
#print axioms Toda.Cylinder.Sine.tests_total
#print axioms Toda.Cylinder.Sine.tests_ext
#print axioms Toda.Cylinder.Sine.reciprocal_ext
#print axioms Toda.OS.Refinement.probe_diff
#print axioms Toda.OS.Refinement.probe_value
#print axioms Toda.OS.Refinement.probe_bound
#print axioms Toda.OS.Refinement.probe_limit
#print axioms Toda.Cylinder.Sine.sampled_value
#print axioms Toda.Cylinder.Sine.Determined.unique
#print axioms Toda.Cylinder.Sine.Determined.full
#print axioms Toda.Cylinder.Sine.Schedule.determined
#print axioms Toda.Cylinder.Sine.Schedule.select_grid
#print axioms Toda.Cylinder.Sine.Schedule.grid_of_orders
#print axioms Toda.Cylinder.Sine.Schedule.elements_of_grid
#print axioms Toda.Cylinder.Sine.tilt_bounds
#print axioms Toda.Cylinder.Sine.peak_nonneg
#print axioms Toda.Cylinder.Sine.peak_bounds
#print axioms Toda.Cylinder.Sine.peak_lt
#print axioms Toda.Cylinder.Sine.Vanishes.diff
#print axioms Toda.Cylinder.Sine.Vanishes.focus
#print axioms Toda.Cylinder.Sine.Vanishes.iterate
#print axioms Toda.Cylinder.Sine.Vanishes.unique
#print axioms Toda.Cylinder.Sine.vector_total
#print axioms Toda.Cylinder.Sine.Model.onto
#print axioms Toda.Cylinder.Sine.trace_eq
#print axioms Toda.Cylinder.Sine.exact_share
#print axioms Toda.Cylinder.Sine.rate_eq
#print axioms Toda.Cylinder.Sine.log_sum
#print axioms Toda.Cylinder.Sine.log_control
#print axioms Toda.Cylinder.Sine.Schedule.mode_limit
#print axioms Toda.Cylinder.Sine.Schedule.term_limit
#print axioms Toda.Cylinder.Sine.Schedule.logs_limit
#print axioms Toda.Cylinder.Sine.log_share
#print axioms Toda.Cylinder.Sine.scaled_norm
#print axioms Toda.Cylinder.Sine.Schedule.share_limit
#print axioms Toda.Cylinder.Sine.Schedule.norm_limit
#print axioms Toda.Cylinder.Sine.test_inner
#print axioms Toda.Cylinder.Sine.lift_test
#print axioms Toda.Cylinder.Sine.lift_test_power
#print axioms Toda.Cylinder.Sine.fill_times
#print axioms Toda.Cylinder.Sine.test_matrix
#print axioms Toda.Cylinder.Sine.Schedule.test_limit
#print axioms Toda.Cylinder.Sine.Schedule.order_zero
#print axioms Toda.Cylinder.Sine.Schedule.all_orders
#print axioms Toda.Cylinder.Sine.Schedule.hamiltonian_of_orders
#print axioms Toda.Cylinder.Sine.Schedule.empty_step
#print axioms Toda.Cylinder.Sine.Schedule.free_determined
#print axioms Toda.Cylinder.Sine.Schedule.free_evolution
#print axioms Toda.Cylinder.Sine.shift_freq
#print axioms Toda.Cylinder.Sine.shift_packet
#print axioms Toda.Cylinder.Sine.shift_coherent
#print axioms Toda.Cylinder.Sine.propagate_add
#print axioms Toda.Cylinder.Sine.response_add
#print axioms Toda.Cylinder.Sine.slab_cons
#print axioms Toda.Cylinder.Sine.reference_state
#print axioms Toda.Cylinder.Sine.state_gram
#print axioms Toda.Cylinder.Sine.slab_matrix
#print axioms Toda.Cylinder.Sine.slab_positive
#print axioms Toda.Cylinder.Sine.X_value
#print axioms Toda.Cylinder.Sine.X_sum
#print axioms Toda.Cylinder.Sine.half_deriv
#print axioms Toda.Cylinder.Sine.half_zero
#print axioms Toda.Cylinder.Sine.slab_zero
#print axioms Toda.Cylinder.Sine.slab_deriv
#print axioms Toda.Cylinder.Sine.blank_step
#print axioms Toda.Cylinder.Sine.jet_deriv
#print axioms Toda.Cylinder.Sine.jet_eq
#print axioms Toda.Cylinder.Sine.jet_zero
#print axioms Toda.Cylinder.Sine.ordered_nonneg
#print axioms Toda.Cylinder.Sine.slabCoeff_nonneg
#print axioms Toda.Cylinder.Sine.slab_term
#print axioms Toda.Cylinder.Sine.on_slice
#print axioms Toda.Cylinder.Sine.Schedule.gasOrder_nonneg
#print axioms Toda.Cylinder.Sine.Schedule.probe_order
#print axioms Toda.Cylinder.Sine.Schedule.positive_of_gas
#print axioms Toda.NN.Mesh.quadrature_integrable
#print axioms Toda.NN.Mesh.quadrature_integral
#print axioms Toda.NN.Mesh.quadrature_eq
#print axioms Toda.NN.Mesh.quadrature_bound
#print axioms Toda.Cylinder.Sine.Schedule.dominated_slab
#print axioms Toda.Cylinder.Sine.Schedule.gas_of_densities
#print axioms Toda.Cylinder.Sine.Schedule.grid_of_densities
