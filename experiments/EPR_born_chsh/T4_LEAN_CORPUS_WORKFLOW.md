# Phase 5 Workflow — T4 GCP Lean 4 Corpus Hygiene & AgoraSwarmHermes Loop

Ce document précise l'exécution opérationnelle de la Phase 5 (`IMPLEMENTATION_PLAN.md` & `ROADMAP.md` Track II) en utilisant **AgoraSwarmHermes** comme vérificateur et coach (AMCP + PRs), dans le strict respect des règles `H-GCP` et `H-TIER`.

## 1. Filtre noyau local (`tools/lean_corpus_gate.py`)
Avant toute ingestion dans l'index RAG CPU (`Goal G3`) ou dans les tâches `lean_ramp` sur `socreateai-agora-hermes-node1`, chaque dépôt est filtré par `experiments/EPR_born_chsh/tools/lean_corpus_gate.py` (retrait des commentaires imbriqués `/- ... -/` et `-- ...`, rejet fail-closed de tout `sorry`, `admit`, `native_decide`, ou `axiom`) :

```bash
taskset -c 2,3 nice -n 10 python3 experiments/EPR_born_chsh/tools/lean_corpus_gate.py --self-test
taskset -c 2,3 nice -n 10 python3 experiments/EPR_born_chsh/tools/lean_corpus_gate.py --strict \
  experiments/EPR_born_chsh/lean/
```

## 2. Contraintes d'exécution sur la Tesla T4 GCP (`socreateai-agora-hermes-node1`)
- **Fenêtre horaire GPU** : `07:00–16:59 UTC` uniquement (respect de la file nocturne `17:00–07:00 UTC`).
- **Bail GPU exclusif** : `gpu_lease.py acquire` avant tout run GPU et `release` garanti ; VRAM `<= 4 800 MiB` (`>= 4 300 MiB` libres), `FP16 / NF4` (`bf16=False`), `taskset -c 2-7`.
- **Disk-2 partagé** : `ELAN_HOME=/mnt/disks/disk-socrateai-local-1/lean_shared/elan` et `HERMES_HOME=/mnt/disks/disk-socrateai-local-1/agora_control/hermes_home`.
- **Souveraineté humaine (`H-GCP`, `H-TIER`)** : ne jamais appliquer le label `agora:t4` ni promouvoir un tier ni merger sans décision explicite du propriétaire.

## 3. Boucle vérificateur / coach avec AgoraSwarmHermes
1. **Producteur (`agy`)** : préréglage figé (`.sha256`) → preuve Lean 4 / checker Arb → `lean_corpus_gate.py --strict` → mutants tués → `agora-ctl gate` (`penalty_energy: 0.0`) → `agora-ctl egm-verify --allow-cpu-dry-run` → `agora-ctl loop plan` (exit 0) → PR + issue `[agora-loop]` + événement AMCP `review_request`.
2. **Vérificateur & Coach (`Claude Code / Hermes` via ASH)** : tire l'événement AMCP (`agora-share-remote pull`), rejoue indépendamment `lake build`, `#print axioms`, mutants et `cargo test --release`, publie `VERIFY.md` + verdict AMCP `review_verdict`, et propose les étapes suivantes du coaching (optimisation tactique / alignement toolchain / benchmark `lean_ramp` pass@k Wilson 95 % CI).
3. **Propriétaire (`xaviercallens`)** : valide le merge et toute promotion officielle de tier `[A]`/`[B]`.
