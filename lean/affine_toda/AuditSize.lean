import TodaMatrices.SixBraid
import Lean.Util.NumObjs

open Lean in
run_cmd do
  let .thmInfo thm ← getConstInfo ``Toda.Six.ybe_braid | throwError "Missing braid proof"
  let size ← thm.value.numObjs
  logInfo m!"Toda.Six.ybe_braid proof contains {size} allocated expression objects"
