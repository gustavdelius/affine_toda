# Theorem index for milestone 14

The 51 theorems below are grouped by namespace, with source lines in parentheses. See the [guide](SCHATTEN_GUIDE.md) for hypotheses and the [audit](audit-schatten.txt) for dependencies.

```lean
import TodaSchatten

#check Toda.Schatten.singular_iff
#check Toda.Schatten.schatten_iff
#check Toda.Schatten.trace_iff
#check Toda.Schatten.soliton_evolution
#check Toda.Schatten.vacuum_evolution
#check Toda.Schatten.physical_class
#check Toda.Schatten.physical_trace
#check Toda.Schatten.resolvent_trace
#check Toda.Schatten.trace_class
#check Toda.Schatten.heat_trace
#check Toda.Schatten.basis_sum
#check Toda.Schatten.continuum
#check Toda.Schatten.error_function
#check Toda.Schatten.shift_independent
```

## Toda.Schatten (51)

| Module | Theorems |
|---|---|
| [Basis](TodaSchatten/Basis.lean) | `cut_apply` (21), `cut_bound` (26), `diagonal_apply` (37), `diagonal_rank` (42), `basis_trace` (59) |
| [Compact](TodaSchatten/Compact.lean) | `scaled_tests` (20), `square_columns` (49), `compact` (68) |
| [Forward](TodaSchatten/Forward.lean) | `test_norm` (18), `schmidt_apply` (30), `schmidt_bound` (41), `forward` (62) |
| [Physical](TodaSchatten/Physical.lean) | `physical_apply` (34), `physical_sum` (37), `physical_inner` (39), `physical_norm_sq` (42) |
| [Imports](TodaSchatten/Imports.lean) | Library imports |
| [Series](TodaSchatten/Series.lean) | `series_limit` (17) |
| [Transport](TodaSchatten/Transport.lean) | `transport` (17), `transport_iff` (32) |
| [Evolution](TodaSchatten/Evolution.lean) | `change_space` (18), `lift_sub` (40), `lift_evolution` (47), `vacuum_evolution` (53), `soliton_evolution` (57) |
| [Reverse](TodaSchatten/Reverse.lean) | `diagonal_bound` (17), `reverse` (32) |
| [Equivalence](TodaSchatten/Equivalence.lean) | `nuclear_iff` (19), `singular_iff` (22), `traceClass_iff` (25), `schatten_iff` (29), `model_iff` (37), `model_compact` (40) |
| [Limit](TodaSchatten/Limit.lean) | `hilbert_limit` (17), `common_limit` (60) |
| [Trace](TodaSchatten/Trace.lean) | `HasTrace.value` (28), `HasTrace.absolute` (32), `HasTrace.compact` (35), `HasTrace.schatten` (39), `trace_iff` (47), `trace_of_summable` (58) |
| [Model](TodaSchatten/Model.lean) | `physical_class` (18), `physical_trace` (21), `relative_trace` (26) |
| [Result](TodaSchatten/Result.lean) | `resolvent_trace` (19), `cyclic` (32), `continuum` (35), `error_function` (38), `trace_class` (45), `heat_trace` (48), `basis_sum` (51), `shift_independent` (55) |
