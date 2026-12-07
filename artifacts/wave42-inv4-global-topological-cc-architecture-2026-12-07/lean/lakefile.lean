import Lake
open Lake DSL

package wave42Inv4 where
  moreLeanArgs := #["-DwarningAsError=true"]

@[default_target]
lean_lib Wave42Inv4Certificate where
  roots := #[`Wave42Inv4Certificate]
