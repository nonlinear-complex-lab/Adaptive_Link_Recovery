set -e
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python predict.py
g++ -fPIC -shared -O3 -std=c++17 episode.cpp -o episode.so
python validate.py "${WORKERS:-1}"
python stress.py "${WORKERS:-1}"
g++ -fPIC -shared -O3 -std=c++17 repeat.cpp -o repeat.so
python repeat.py
