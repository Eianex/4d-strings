import Mathlib

/-!
# FourDStrings.Basic

Shared definitions. Keep this file small; put each topic in its own module
(e.g. `FourDStrings/Modular/Eta.lean`) and import it from `FourDStrings.lean`.
-/

namespace FourDStrings

/-- Critical dimension of the bosonic string. -/
def bosonicCriticalDim : ℕ := 26

/-- Critical dimension of the superstring. -/
def superCriticalDim : ℕ := 10

/-- Number of transverse (light-cone) directions of the bosonic string. -/
theorem bosonic_transverse : bosonicCriticalDim - 2 = 24 := by
  decide

end FourDStrings
