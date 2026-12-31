import Lake
open Lake DSL

-- Self-contained Lean project of track Q (charged honeycomb shells). Mathlib is pinned by lake-manifest.json.
package honeycomb_shells

require mathlib from git
  "https://github.com/leanprover-community/mathlib4.git" @ "v4.34.0-rc2"

@[default_target]
lean_lib HoneycombShells
