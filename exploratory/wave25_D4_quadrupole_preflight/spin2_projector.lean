import Init

namespace Wave25D4

def delta (i j : Fin 3) : Int := if i = j then 1 else 0

def basis (a : Fin 5) (i j : Fin 3) : Int :=
  if a.val = 0 then
    if i.val = 0 ∧ j.val = 0 then 1 else if i.val = 1 ∧ j.val = 1 then -1 else 0
  else if a.val = 1 then
    if i.val = 0 ∧ j.val = 0 then 1 else if i.val = 1 ∧ j.val = 1 then 1 else if i.val = 2 ∧ j.val = 2 then -2 else 0
  else if a.val = 2 then
    if (i.val = 0 ∧ j.val = 1) ∨ (i.val = 1 ∧ j.val = 0) then 1 else 0
  else if a.val = 3 then
    if (i.val = 0 ∧ j.val = 2) ∨ (i.val = 2 ∧ j.val = 0) then 1 else 0
  else
    if (i.val = 1 ∧ j.val = 2) ∨ (i.val = 2 ∧ j.val = 1) then 1 else 0

def trace (a : Fin 5) : Int :=
  basis a 0 0 + basis a 1 1 + basis a 2 2

def sum3 (f : Fin 3 → Int) : Int := f 0 + f 1 + f 2

def scaledProjector (i j k l : Fin 3) : Int :=
  3 * (delta i k * delta j l + delta i l * delta j k) - 2 * delta i j * delta k l

def projectorAction (a : Fin 5) (i j : Fin 3) : Int :=
  sum3 (fun k => sum3 (fun l => scaledProjector i j k l * basis a k l))

theorem basis_symmetric : ∀ (a : Fin 5) (i j : Fin 3), basis a i j = basis a j i := by
  decide

theorem basis_trace_free : ∀ (a : Fin 5), trace a = 0 := by
  decide

theorem scaled_spin2_projector_action :
    ∀ (a : Fin 5) (i j : Fin 3), projectorAction a i j = 6 * basis a i j := by
  decide

#print axioms basis_symmetric
#print axioms basis_trace_free
#print axioms scaled_spin2_projector_action

end Wave25D4
