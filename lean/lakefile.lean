import Lake
open Lake DSL

package vishnyakova where
  moreLeanArgs := #["-DwarningAsError=true"]

@[default_target]
lean_lib Vishnyakova where
  roots := #[`Main, `AuditAxioms]
