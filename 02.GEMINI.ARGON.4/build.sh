g++ -O3 -std=c++17 chargino_mc.cpp -o chargino_mc.exe

# Générer 1000 événements, seed=42, phase phi_mu=90 degrés
./chargino_mc.exe 1000 42 90.0 events_phi90.txt
