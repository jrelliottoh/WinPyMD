@echo off
setlocal
wsl.exe -- bash -lc "work=$HOME/gromacs-work; run=$(find $work -mindepth 1 -maxdepth 1 -type d -name 'LiqMix-*' | sort | tail -n 1); case $run in '') echo No_LiqMix_run_found; exit 1;; esac; replica=$(find $run -type f -name prod.mdp -exec dirname {} \; | sort | tail -n 1); case $replica in '') echo No_replica_with_prod_mdp_in_latest_run; exit 1;; esac; log=$replica/prod.log; echo Waiting_for_production_log_$log; while [ ! -f $log ]; do sleep 2; done; tail -n 20 -f $log"
exit /b %ERRORLEVEL%
