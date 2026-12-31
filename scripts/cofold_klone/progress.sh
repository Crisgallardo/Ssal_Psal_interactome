#!/usr/bin/env bash
# Where the campaign actually stands. Run from the bundle root.
#
# Note the two log directories:
#   logs/          SLURM stdout/stderr, one file per array task
#   results/logs/  per-task application log (Boltz's own output)
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1

TOTAL=$(( $(wc -l < manifest/run_list.tsv 2>/dev/null || echo 1) - 1 ))
MSA=$(ls msa/*.a3m 2>/dev/null | wc -l | tr -d ' ')
CIF=$(ls results/cif/*.cif 2>/dev/null | wc -l | tr -d ' ')
PAE=$(ls results/pae/*.npz 2>/dev/null | wc -l | tr -d ' ')
FAIL=$(ls results/failed/*.txt 2>/dev/null | wc -l | tr -d ' ')
FLAG=$(ls results/flags/*.txt 2>/dev/null | wc -l | tr -d ' ')
ROWS=$(( $(wc -l < results/metrics.tsv 2>/dev/null || echo 1) - 1 ))

echo "MSAs present:        $MSA"
echo "runs in list:        $TOTAL"
echo "structures finished: $CIF"
echo "PAE matrices saved:  $PAE"
echo "hard failures:       $FAIL"
echo "flagged (reduced MSA after OOM): $FLAG"
echo "rows in metrics.tsv: $ROWS"
echo
echo "-- queue (by job name; a bare squeue shows unrelated jobs too) --"
squeue -u "$USER" -n cofold-psal -o "%.10i %.9P %.3t %.10M %R" 2>/dev/null | head -20
echo
echo "If squeue is empty that means DEAD OR DONE, not done. Check:"
echo "  sacct -u \$USER -n cofold-psal --format=JobID,State,ExitCode,Elapsed -X | tail"
echo "  (FAILED with 00:00:00 elapsed = died in the prologue; read logs/cofold_*_0.out)"
echo
echo "Finished structures is NOT the same counter as metrics rows —"
echo "collecting metrics is a separate pass: scripts/collect_metrics.py"
