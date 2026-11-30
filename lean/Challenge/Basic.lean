import LewMain
import LewVertexLink
import LewCodimensionFour
import LewUniversalCutoff
import LewWeightedCutoff
import LewLowRanks
import LewShifted
import LewCone

/-!
# Alan Lew's Conjecture 1.5 — Formalized Summary & Foundation Audit

This module re-exports the headline theorems of the Lean 4.33.1 formalization
and audits their foundational dependencies via `#print axioms`.

Every theorem below depends only on the standard Lean foundations
(`propext`, `Classical.choice`, `Quot.sound`) — with zero unproven gaps
and zero kernel-bypassing reduction shortcuts.
-/

-- Diagonal witness & structural obstruction (LewMain)
#print axioms LewDiagonal.diagonal_witness

-- Universal and weighted rank cutoffs
#print axioms LewStructural.universal_cutoff
#print axioms LewStructural.universal_cutoff_on_support
#print axioms LewStructural.weighted_universal_cutoff
#print axioms LewStructural.weighted_affine_bound

-- Low ranks (weighted first and second eigenvalue sums)
#print axioms LewDiagonal.weighted_first_index
#print axioms LewDiagonal.weighted_second_index

-- Codimension-four cutoff & rank-two tail
#print axioms LewCutoffs.codimension_four_cutoff
#print axioms LewCutoffs.rank_two_tail

-- Cone invariance & vertex-link induction
#print axioms LewLink.cone_top_sum
#print axioms LewLink.cone_budget_iff
#print axioms LewLink.vertex_link_induction
#print axioms LewLink.subdiagonal_tail
#print axioms LewLink.triangle_rank_three_four_at_vertex
#print axioms LewLink.triangle_rank_three_two_at_edge

-- Shifted complexes spectral reduction
#print axioms LewCore.shifted_spectral_reduction
#print axioms LewCore.shifted_charpoly_reduction
