# Stage 7 from start to finish, from the project folder in Git Bash:  bash cad/run_stage7.sh      About 35 min. SolidWorks must be closed.
# Builds only the parts that are missing from cad/full; delete a part there to have it built again.
w() { until ! tasklist | grep -qi "sldworks.exe"; do sleep 3; done; sleep 3; }
P=".venv/Scripts/python -u -m"
w; $P cad.full --missing > b.log 2>&1; w; $P cad.weights > w.log 2>&1; $P cad.assemble > a.log 2>&1; w; $P cad.step_check > s.log 2>&1; $P cad.drawings > d.log 2>&1
grep "FAILED\|problems \[(" b.log | cut -c1-250; tr '\n' ' ' < w.log; cat a.log s.log; tail -4 d.log
