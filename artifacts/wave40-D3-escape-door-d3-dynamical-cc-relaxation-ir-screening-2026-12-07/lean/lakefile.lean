import Lake
open Lake DSL

package wave40d3 where
  leanOptions := #[⟨`warningAsError, true⟩]

@[default_target]
lean_lib Wave40D3Certificate where
  roots := #[`Wave40D3Certificate]
