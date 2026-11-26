g++ -O3 -std=c++17 chargino_mc.cpp -o chargino_mc.exe

# Générer 1000 événements, seed=42, phase phi_mu=90 degrés
./chargino_mc.exe --n 10000 --seed 42 --phi-deg 90 --out  events_phi90.txt
