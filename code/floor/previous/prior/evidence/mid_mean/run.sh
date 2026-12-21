set -eu
python3 better.py
python3 control.py
g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all check.cpp -o check
./check <inp >out
python3 quadratic.py
