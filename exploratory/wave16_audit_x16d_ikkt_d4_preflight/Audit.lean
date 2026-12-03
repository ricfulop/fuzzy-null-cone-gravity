namespace X16D

-- Clear the positive denominators before checking the widths.
theorem strict_sdp_spread_gt_one_percent :
    100 * (442 - 432 : Nat) > 437 := by decide

theorem relaxed_sdp_spread_lt_one_percent :
    100 * (437455 - 436068 : Nat) < 436000 := by decide

theorem su3_radial_spread_gt_five_percent :
    20 * (1868 - 197 : Nat) > 690 := by decide

theorem localized_partition_residue :
    (8960 : Nat) + 32000 = 40960 := by decide

#print axioms strict_sdp_spread_gt_one_percent
#print axioms relaxed_sdp_spread_lt_one_percent
#print axioms su3_radial_spread_gt_five_percent
#print axioms localized_partition_residue

end X16D
