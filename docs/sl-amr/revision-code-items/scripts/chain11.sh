# chain11.sh: run11.sh as soon as the build of leia-kz11 has ended
R=${LEIA_FE_ROOT:?}; cd $R
for i in $(seq 1 400); do [ -f tmp/kz11/build.done ] && break; sleep 30; done
[ -f tmp/kz11/build.done ] || { echo "no build" > tmp/kz11/run.done; exit 1; }
bash tmp/kz11/run11.sh
