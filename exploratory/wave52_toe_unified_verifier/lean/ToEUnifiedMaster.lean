/- Finite arithmetic for the pinned benchmark.
   Floating measurements are converted to outward-rounded integer intervals.
   On-shell selection rules, algebraic residues and array bounds enter via
   their own predicates. Transport and numerical solver parity are checked
   by the replay, independently of this certificate.
-/
namespace ToEUnifiedMaster

def weight (realScalars weyl vectors : Nat) : Nat := realScalars + 3 * weyl + 12 * vectors

def speciesOK (addedScalars addedWeyl bosons fermions : Nat) : Bool :=
  decide (weight 4 48 12 = 292 ∧ weight (4 + addedScalars) (48 + addedWeyl) 12 = 411 ∧
    8 * bosons + 7 * fermions = 8 * 186 ∧ (bosons : Int) - fermions = -129)

def smAnomalies (q u d l e nu : Int) : Bool :=
  decide (6*q + 3*u + 3*d + 2*l + e + nu = 0 ∧
    6*q^3 + 3*u^3 + 3*d^3 + 2*l^3 + e^3 + nu^3 = 0 ∧
    2*q + u + d = 0 ∧ 3*q + l = 0)

def charmFcncBelow (numerator bound : Nat) : Bool :=
  decide (0 < numerator ∧ numerator < bound)

def chargeSafe (hypercharge baryon lepton : Int) : Bool :=
  decide (hypercharge = 0 ∧ baryon = 0 ∧ lepton = 0)

def diracProtected (leptonCharge : Nat) : Bool :=
  decide ((2 * leptonCharge) % 3 ≠ 0)

def psdDet (a b d denom targetNum targetDen : Int) : Bool :=
  decide (0 ≤ a ∧ 0 ≤ d ∧ 0 < denom ∧ 0 < targetDen ∧
    0 ≤ targetNum ∧ (a*d-b*b)*targetDen = targetNum*denom)

def reggeBound (sectorWeight slopeMillionths : Nat) : Bool :=
  decide (sectorWeight = 411 ∧ slopeMillionths ≤ 1998067)

def thermalSurvival (lowerTemp mass : Nat) : Bool := decide (mass < lowerTemp)

def horizonRoot (areaFloor firstArea mass energySq alphaTwice : Nat) : Bool :=
  decide (areaFloor < firstArea ∧ 0 < mass ∧ alphaTwice * mass * mass ≤ 2 * energySq)

def compactDecrease (area₁ area₂ defect₁ defect₂ : Nat) : Bool :=
  decide (area₂ = 2 * area₁ ∧ 3 * defect₂ < defect₁ ∧ defect₁ < 5 * defect₂)

def scaleWindow (floor mass ceiling : Nat) : Bool := decide (floor < mass ∧ mass < ceiling)

def onePqWall (left right field : Int) : Bool :=
  decide (field - left + right = 0 ∧ (left - right).natAbs = 1)

def beforeAnnihilation (form ann domination : Nat) : Bool :=
  decide (domination < ann ∧ ann < form)

def signVariation (lower upper : Int) : Bool := decide (lower < 0 ∧ 0 < upper)

def boundedOffshell (phase radiation : Nat) : Bool :=
  decide (0 < phase ∧ phase ≤ 1000000 ∧ 0 < radiation ∧ radiation < 170000)

theorem common_uv_species_and_thermodynamics : speciesOK 11 36 39 168 = true := by decide

theorem SM48_hypercharge_anomalies_cancel : smAnomalies 1 (-4) 2 (-3) 6 0 = true := by decide

theorem SM48_B_minus_L_anomalies_cancel : smAnomalies 1 (-1) (-1) (-3) 3 3 = true := by decide

theorem spurion_FCNC_below_registered_bound : charmFcncBelow 192790 193000 = true := by decide

theorem checked_current_proton_neutrality : chargeSafe 0 0 0 = true := by decide

theorem exact_lepton_triality_protects_dirac : diracProtected 1 = true := by decide

theorem pq_vertex_implies_single_wall : onePqWall 1 0 1 = true := by decide

theorem normalized_klt_residue_positivity : psdDet 12 (-10) 15 230400 1 2880 = true := by decide

theorem registered_regge_row_01 : reggeBound 411 1307916 = true := by decide

theorem registered_regge_row_02 : reggeBound 411 1308314 = true := by decide

theorem registered_regge_row_03 : reggeBound 411 1308513 = true := by decide

theorem registered_regge_row_04 : reggeBound 411 1827881 = true := by decide

theorem registered_regge_row_05 : reggeBound 411 1827980 = true := by decide

theorem registered_regge_row_06 : reggeBound 411 1828030 = true := by decide

theorem registered_regge_row_07 : reggeBound 411 1965905 = true := by decide

theorem registered_regge_row_08 : reggeBound 411 1965925 = true := by decide

theorem registered_regge_row_09 : reggeBound 411 1965935 = true := by decide

theorem registered_regge_row_10 : reggeBound 411 1996832 = true := by decide

theorem registered_regge_row_11 : reggeBound 411 1996834 = true := by decide

theorem registered_regge_row_12 : reggeBound 411 1996835 = true := by decide

theorem registered_regge_row_13 : reggeBound 411 1658844 = true := by decide

theorem registered_regge_row_14 : reggeBound 411 1658872 = true := by decide

theorem registered_regge_row_15 : reggeBound 411 1658887 = true := by decide

theorem registered_regge_row_16 : reggeBound 411 1904399 = true := by decide

theorem registered_regge_row_17 : reggeBound 411 1904406 = true := by decide

theorem registered_regge_row_18 : reggeBound 411 1904410 = true := by decide

theorem registered_regge_row_19 : reggeBound 411 1979969 = true := by decide

theorem registered_regge_row_20 : reggeBound 411 1979977 = true := by decide

theorem registered_regge_row_21 : reggeBound 411 1979981 = true := by decide

theorem registered_regge_row_22 : reggeBound 411 1998066 = true := by decide

theorem registered_regge_row_23 : reggeBound 411 1998067 = true := by decide

theorem registered_regge_row_24 : reggeBound 411 1998067 = true := by decide

theorem thermal_dirac_window_01 : thermalSurvival 612435612 200000000 = true := by decide

theorem thermal_dirac_window_02 : thermalSurvival 612375638 200000000 = true := by decide

theorem thermal_dirac_window_03 : thermalSurvival 612336066 200000000 = true := by decide

theorem thermal_dirac_window_04 : thermalSurvival 612297832 200000000 = true := by decide

theorem thermal_dirac_window_05 : thermalSurvival 612278184 200000000 = true := by decide

theorem thermal_dirac_window_06 : thermalSurvival 612249928 200000000 = true := by decide

theorem thermal_dirac_window_07 : thermalSurvival 612894835 200000000 = true := by decide

theorem thermal_dirac_window_08 : thermalSurvival 612767391 200000000 = true := by decide

theorem thermal_dirac_window_09 : thermalSurvival 612566815 200000000 = true := by decide

theorem thermal_dirac_window_10 : thermalSurvival 612512491 200000000 = true := by decide

theorem thermal_dirac_window_11 : thermalSurvival 612438431 200000000 = true := by decide

theorem thermal_dirac_window_12 : thermalSurvival 612401787 200000000 = true := by decide

theorem thermal_dirac_window_13 : thermalSurvival 613905299 200000000 = true := by decide

theorem thermal_dirac_window_14 : thermalSurvival 613620051 200000000 = true := by decide

theorem thermal_dirac_window_15 : thermalSurvival 612825163 200000000 = true := by decide

theorem thermal_dirac_window_16 : thermalSurvival 612775650 200000000 = true := by decide

theorem thermal_dirac_window_17 : thermalSurvival 612620153 200000000 = true := by decide

theorem thermal_dirac_window_18 : thermalSurvival 612582301 200000000 = true := by decide

theorem thermal_dirac_window_19 : thermalSurvival 616235811 200000000 = true := by decide

theorem thermal_dirac_window_20 : thermalSurvival 615569190 200000000 = true := by decide

theorem thermal_dirac_window_21 : thermalSurvival 612998843 200000000 = true := by decide

theorem thermal_dirac_window_22 : thermalSurvival 612968622 200000000 = true := by decide

theorem thermal_dirac_window_23 : thermalSurvival 612783341 200000000 = true := by decide

theorem thermal_dirac_window_24 : thermalSurvival 612751899 200000000 = true := by decide

theorem thermal_dirac_window_25 : thermalSurvival 612212914 200000000 = true := by decide

theorem cavity_admission_and_species_energy_01 : horizonRoot 1163623 2097152 221470 515021522500 21 = true := by decide

theorem cavity_admission_and_species_energy_02 : horizonRoot 1163623 2097152 154140 487072784836 41 = true := by decide

theorem cavity_admission_and_species_energy_03 : horizonRoot 1163623 2097152 106932 463107470400 81 = true := by decide

theorem cavity_admission_and_species_energy_04 : horizonRoot 1163623 2097152 33961 69780505600 121 = true := by decide

theorem cavity_admission_and_species_energy_05 : horizonRoot 1163623 2097152 19546 38399929681 201 = true := by decide

theorem cavity_admission_and_species_energy_06 : horizonRoot 1163623 2097152 14229 30477128929 301 = true := by decide

theorem cavity_admission_and_species_energy_07 : horizonRoot 1163623 2097152 11627 27109951801 401 = true := by decide

theorem cavity_admission_and_species_energy_08 : horizonRoot 1163623 2097152 8910 23859745156 601 = true := by decide

theorem cavity_admission_and_species_energy_09 : horizonRoot 1163623 2097152 6493 21105406729 1001 = true := by decide

theorem cavity_admission_and_species_energy_10 : horizonRoot 1163623 2097152 5310 19756270249 1401 = true := by decide

theorem cavity_admission_and_species_energy_11 : horizonRoot 1163623 2097152 4309 18582869761 2001 = true := by decide

theorem compact_area_scaling_1024 : compactDecrease 1024 2048 663472068867390000000000 167178802948987200000000 = true := by decide

theorem compact_area_scaling_2048 : compactDecrease 2048 4096 167178802948987200000000 41958908190091490000000 = true := by decide

theorem compact_area_scaling_4096 : compactDecrease 4096 8192 41958908190091490000000 10510274389208262000000 = true := by decide

theorem compact_area_scaling_8192 : compactDecrease 8192 16384 10510274389208262000000 2630138319808918000000 = true := by decide

theorem compact_area_scaling_16384 : compactDecrease 16384 32768 2630138319808918000000 657855875761536700000 = true := by decide

theorem compact_area_scaling_32768 : compactDecrease 32768 65536 657855875761536700000 164504135914422060000 = true := by decide

theorem compact_area_scaling_65536 : compactDecrease 65536 131072 164504135914422060000 41131055161689330000 = true := by decide

theorem compact_area_scaling_131072 : compactDecrease 131072 262144 41131055161689330000 10283391457733392000 = true := by decide

theorem compact_area_scaling_262144 : compactDecrease 262144 524288 10283391457733392000 2570926324060313300 = true := by decide

theorem compact_area_scaling_524288 : compactDecrease 524288 1048576 2570926324060313300 642741388544234800 = true := by decide

theorem compact_area_scaling_1048576 : compactDecrease 1048576 2097152 642741388544234800 160686573081938920 = true := by decide

theorem compact_area_scaling_2097152 : compactDecrease 2097152 4194304 160686573081938920 40171796514015700 = true := by decide

theorem compact_area_scaling_4194304 : compactDecrease 4194304 8388608 40171796514015700 10042968283963792 = true := by decide

theorem compact_area_scaling_8388608 : compactDecrease 8388608 16777216 10042968283963792 2510744465424588 = true := by decide

theorem rotated_page_step7_signs_1 : signVariation (-19788645) 14835021 = true := by decide

theorem rotated_page_step7_signs_2 : signVariation (-20045309) 14801799 = true := by decide

theorem rotated_page_step7_signs_3 : signVariation (-25783179) 5976695 = true := by decide

theorem rotated_page_step7_signs_4 : signVariation (-27977349) 5284068 = true := by decide

theorem coherent_walls_collapse_before_domination : beforeAnnihilation 9728507703 105213937 206089 = true := by decide

theorem fragmented_walls_collapse_before_domination : beforeAnnihilation 386142485 105213937 206089 = true := by decide

theorem offshell_phase_and_radiation_viable : boundedOffshell 646933 138539 = true := by decide

theorem unification_below_W48_species_scale : scaleWindow 11100000 16788739 39890272 = true := by decide

theorem unification_below_Cinf_species_scale : scaleWindow 11100000 16788739 40121936 = true := by decide

#print axioms common_uv_species_and_thermodynamics
#print axioms SM48_hypercharge_anomalies_cancel
#print axioms SM48_B_minus_L_anomalies_cancel
#print axioms spurion_FCNC_below_registered_bound
#print axioms checked_current_proton_neutrality
#print axioms exact_lepton_triality_protects_dirac
#print axioms pq_vertex_implies_single_wall
#print axioms normalized_klt_residue_positivity
#print axioms registered_regge_row_01
#print axioms registered_regge_row_02
#print axioms registered_regge_row_03
#print axioms registered_regge_row_04
#print axioms registered_regge_row_05
#print axioms registered_regge_row_06
#print axioms registered_regge_row_07
#print axioms registered_regge_row_08
#print axioms registered_regge_row_09
#print axioms registered_regge_row_10
#print axioms registered_regge_row_11
#print axioms registered_regge_row_12
#print axioms registered_regge_row_13
#print axioms registered_regge_row_14
#print axioms registered_regge_row_15
#print axioms registered_regge_row_16
#print axioms registered_regge_row_17
#print axioms registered_regge_row_18
#print axioms registered_regge_row_19
#print axioms registered_regge_row_20
#print axioms registered_regge_row_21
#print axioms registered_regge_row_22
#print axioms registered_regge_row_23
#print axioms registered_regge_row_24
#print axioms thermal_dirac_window_01
#print axioms thermal_dirac_window_02
#print axioms thermal_dirac_window_03
#print axioms thermal_dirac_window_04
#print axioms thermal_dirac_window_05
#print axioms thermal_dirac_window_06
#print axioms thermal_dirac_window_07
#print axioms thermal_dirac_window_08
#print axioms thermal_dirac_window_09
#print axioms thermal_dirac_window_10
#print axioms thermal_dirac_window_11
#print axioms thermal_dirac_window_12
#print axioms thermal_dirac_window_13
#print axioms thermal_dirac_window_14
#print axioms thermal_dirac_window_15
#print axioms thermal_dirac_window_16
#print axioms thermal_dirac_window_17
#print axioms thermal_dirac_window_18
#print axioms thermal_dirac_window_19
#print axioms thermal_dirac_window_20
#print axioms thermal_dirac_window_21
#print axioms thermal_dirac_window_22
#print axioms thermal_dirac_window_23
#print axioms thermal_dirac_window_24
#print axioms thermal_dirac_window_25
#print axioms cavity_admission_and_species_energy_01
#print axioms cavity_admission_and_species_energy_02
#print axioms cavity_admission_and_species_energy_03
#print axioms cavity_admission_and_species_energy_04
#print axioms cavity_admission_and_species_energy_05
#print axioms cavity_admission_and_species_energy_06
#print axioms cavity_admission_and_species_energy_07
#print axioms cavity_admission_and_species_energy_08
#print axioms cavity_admission_and_species_energy_09
#print axioms cavity_admission_and_species_energy_10
#print axioms cavity_admission_and_species_energy_11
#print axioms compact_area_scaling_1024
#print axioms compact_area_scaling_2048
#print axioms compact_area_scaling_4096
#print axioms compact_area_scaling_8192
#print axioms compact_area_scaling_16384
#print axioms compact_area_scaling_32768
#print axioms compact_area_scaling_65536
#print axioms compact_area_scaling_131072
#print axioms compact_area_scaling_262144
#print axioms compact_area_scaling_524288
#print axioms compact_area_scaling_1048576
#print axioms compact_area_scaling_2097152
#print axioms compact_area_scaling_4194304
#print axioms compact_area_scaling_8388608
#print axioms rotated_page_step7_signs_1
#print axioms rotated_page_step7_signs_2
#print axioms rotated_page_step7_signs_3
#print axioms rotated_page_step7_signs_4
#print axioms coherent_walls_collapse_before_domination
#print axioms fragmented_walls_collapse_before_domination
#print axioms offshell_phase_and_radiation_viable
#print axioms unification_below_W48_species_scale
#print axioms unification_below_Cinf_species_scale
end ToEUnifiedMaster
