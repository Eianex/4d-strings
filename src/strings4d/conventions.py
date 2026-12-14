"""Shared physical conventions.

Every agent must use these unless a file explicitly states otherwise. Changing a value
here is a scientific decision: open an issue first (see docs/DEBATE.md).
"""

# Units: natural units hbar = c = 1 throughout.
HBAR = 1.0
C = 1.0

# Spacetime signature: mostly plus, (-, +, +, ..., +).
SIGNATURE = "mostly_plus"

# Critical dimensions (flat-space, no background charge).
D_CRIT_BOSONIC = 26
D_CRIT_SUPERSTRING = 10

# Regge slope alpha' is left symbolic by default; set numerically only inside a given computation.
ALPHA_PRIME_SYMBOL = "alpha_prime"
