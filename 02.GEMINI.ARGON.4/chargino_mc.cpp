#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <complex>
#include <random>
#include <string>
#include <stdexcept>

constexpr double PI = 3.14159265358979323846;
constexpr double GEV2_TO_PB = 0.389379338e9; // Conversion GeV^-2 -> pb

struct MSSMParams {
    double sqrt_s = 189.0;      // Energie dans le centre de masse LEP2 (GeV)
    double M2     = 100.0;      // Paramètre de masse Wino (GeV)
    double abs_mu = 150.0;      // Module de mu (GeV)
    double phi_mu = 0.0;        // Phase de mu (radians)
    double tan_b  = 2.0;        // tan(beta)
    double m_snu  = 150.0;      // Masse du sneutrino électronique (GeV)

    // Constantes électrofaibles
    double M_W    = 80.42;
    double M_Z    = 91.1876;
    double G_Z    = 2.4952;
    double sin2_W = 0.2312;
    double alpha  = 1.0 / 128.0; // alpha_em(M_Z)
};

struct CharginoSector {
    double m1;      // Masse du chargino léger (GeV)
    double m2;      // Masse du chargino lourd (GeV)
    double V11_sq;  // |V_11|^2
    double V12_sq;  // |V_12|^2
    double U11_sq;  // |U_11|^2
    double U12_sq;  // |U_12|^2
};

// Diagonalisation analytique exacte de la matrice hermitienne 2x2
// pour extraire |V_11|^2, |U_11|^2 et les masses m1, m2.
CharginoSector diagonalize_charginos(const MSSMParams& p) {
    double beta = std::atan(p.tan_b);
    double sb = std::sin(beta);
    double cb = std::cos(beta);

    std::complex<double> mu = std::polar(p.abs_mu, p.phi_mu);
    std::complex<double> X11(p.M2, 0.0);
    std::complex<double> X12(std::sqrt(2.0) * p.M_W * sb, 0.0);
    std::complex<double> X21(std::sqrt(2.0) * p.M_W * cb, 0.0);
    std::complex<double> X22 = mu;

    // 1. Matrice H_V = X^dagger X (donne les vecteurs propres V)
    double hv11 = std::norm(X11) + std::norm(X21);
    double hv22 = std::norm(X12) + std::norm(X22);
    std::complex<double> hv12 = std::conj(X11) * X12 + std::conj(X21) * X22;

    double tr = hv11 + hv22;
    double diff_v = hv11 - hv22;
    double disc = std::sqrt(diff_v * diff_v + 4.0 * std::norm(hv12));

    double m1_sq = 0.5 * (tr - disc);
    double m2_sq = 0.5 * (tr + disc);

    // 2. Matrice H_U = X X^dagger (donne les vecteurs propres U)
    double hu11 = std::norm(X11) + std::norm(X12);
    double hu22 = std::norm(X21) + std::norm(X22);
    double diff_u = hu11 - hu22;

    CharginoSector res;
    res.m1 = std::sqrt(std::max(0.0, m1_sq));
    res.m2 = std::sqrt(std::max(0.0, m2_sq));

    // Pour une matrice hermitienne 2x2, la plus petite valeur propre vérifie :
    // |v_11|^2 = 0.5 * (1 - (H11 - H22) / disc)
    if (disc > 1e-12) {
        res.V11_sq = 0.5 * (1.0 - diff_v / disc);
        res.V12_sq = 1.0 - res.V11_sq;
        res.U11_sq = 0.5 * (1.0 - diff_u / disc);
        res.U12_sq = 1.0 - res.U11_sq;
    } else {
        res.V11_sq = 1.0; res.V12_sq = 0.0;
        res.U11_sq = 1.0; res.U12_sq = 0.0;
    }

    return res;
}

// Section efficace différentielle d(sigma)/d(cos theta) en pb
double dsigma_dcostheta(double cos_theta, const MSSMParams& p, const CharginoSector& c) {
    double s = p.sqrt_s * p.sqrt_s;
    if (p.sqrt_s <= 2.0 * c.m1) return 0.0;

    double beta_chi = std::sqrt(1.0 - 4.0 * c.m1 * c.m1 / s);
    double sW2 = p.sin2_W;
    double cW2 = 1.0 - sW2;

    // Couplages du Z aux électrons
    double gL_e = -0.5 + sW2;
    double gR_e = sW2;

    // Couplages du Z aux charginos légers (O'^L_11, O'^R_11)
    double OL_11 = -c.V11_sq - 0.5 * c.V12_sq + sW2;
    double OR_11 = -c.U11_sq - 0.5 * c.U12_sq + sW2;

    // Propagateurs (Z en voie s, sneutrino en voie t)
    std::complex<double> D_Z = s / std::complex<double>(s - p.M_Z * p.M_Z, p.M_Z * p.G_Z);
    double t = c.m1 * c.m1 - 0.5 * s * (1.0 - beta_chi * cos_theta);
    double D_snu = s / (t - p.m_snu * p.m_snu);

    // Amplitudes d'hélicité réduites Q_ab
    std::complex<double> Q_LL = 1.0 + (D_Z / (sW2 * cW2)) * gL_e * OL_11 + (D_snu / (2.0 * sW2)) * c.V11_sq;
    std::complex<double> Q_LR = 1.0 + (D_Z / (sW2 * cW2)) * gL_e * OR_11;
    std::complex<double> Q_RL = 1.0 + (D_Z / (sW2 * cW2)) * gR_e * OL_11;
    std::complex<double> Q_RR = 1.0 + (D_Z / (sW2 * cW2)) * gR_e * OR_11;

    double Q_LL_2 = std::norm(Q_LL);
    double Q_LR_2 = std::norm(Q_LR);
    double Q_RL_2 = std::norm(Q_RL);
    double Q_RR_2 = std::norm(Q_RR);

    double term1 = (1.0 + beta_chi * beta_chi * cos_theta * cos_theta) * (Q_LL_2 + Q_LR_2 + Q_RL_2 + Q_RR_2);
    double term2 = 2.0 * (1.0 - beta_chi * beta_chi) * std::real(Q_LL * std::conj(Q_LR) + Q_RL * std::conj(Q_RR));
    double term3 = 2.0 * beta_chi * cos_theta * (Q_LL_2 - Q_LR_2 - Q_RL_2 + Q_RR_2);

    double prefactor = (PI * p.alpha * p.alpha * beta_chi) / (8.0 * s);
    return prefactor * (term1 + term2 + term3) * GEV2_TO_PB;
}

int main(int argc, char* argv[]) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0]
                  << " <n_events> <seed> <phi_mu_deg> [output_file]\n"
                  << "Exemple: " << argv[0] << " 1000 42 90.0 chargino_events.txt\n";
        return 1;
    }

    int n_events = std::stoi(argv[1]);
    unsigned int seed = static_cast<unsigned int>(std::stoul(argv[2]));
    double phi_mu_deg = std::stod(argv[3]);
    std::string out_filename = (argc >= 5) ? argv[4] : "chargino_events.txt";

    MSSMParams params;
    params.phi_mu = phi_mu_deg * PI / 180.0;

    CharginoSector chi = diagonalize_charginos(params);

    std::cout << "=== Paramètres MSSM ===\n"
              << "sqrt(s) = " << params.sqrt_s << " GeV | M2 = " << params.M2
              << " GeV | |mu| = " << params.abs_mu << " GeV | phi_mu = " << phi_mu_deg << " deg\n"
              << "Masse chargino léger m(chi_1+-) = " << chi.m1 << " GeV\n"
              << "Masse chargino lourd m(chi_2+-) = " << chi.m2 << " GeV\n";

    if (params.sqrt_s <= 2.0 * chi.m1) {
        std::cerr << "Erreur : Production cinématiquement interdite (sqrt(s) <= 2 * m_chi1).\n";
        return 1;
    }

    // 1. Recherche du maximum de d(sigma)/d(cos theta) pour la méthode de réjection
    const int n_scan = 2000;
    double f_max = 0.0;
    double sigma_tot = 0.0;
    double dcos = 2.0 / n_scan;

    for (int i = 0; i <= n_scan; ++i) {
        double c = -1.0 + i * dcos;
        double val = dsigma_dcostheta(c, params, chi);
        if (val > f_max) f_max = val;
        if (i < n_scan) sigma_tot += val * dcos;
    }
    f_max *= 1.05; // Marge de sécurité de 5%

    std::cout << "Section efficace totale estimée : " << std::fixed << std::setprecision(4)
              << sigma_tot << " pb\n";

    // 2. Initialisation du générateur aléatoire (Mersenne Twister)
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> dist_cos(-1.0, 1.0);
    std::uniform_real_distribution<double> dist_phi(0.0, 2.0 * PI);
    std::uniform_real_distribution<double> dist_u(0.0, f_max);

    std::ofstream outfile(out_filename);
    if (!outfile) {
        std::cerr << "Erreur : Impossible d'ouvrir " << out_filename << " en écriture.\n";
        return 1;
    }

    // En-tête du fichier de sortie
    outfile << "# e+ e- -> chi1+ chi1- | sqrt(s)=" << params.sqrt_s
            << " GeV | m_chi1=" << chi.m1 << " GeV | phi_mu=" << phi_mu_deg
            << " deg | seed=" << seed << "\n";
    outfile << "# event_id  px+  py+  pz+  E+  px-  py-  pz-  E-\n";
    outfile << std::scientific << std::setprecision(6);

    double E = 0.5 * params.sqrt_s;
    double p_mag = std::sqrt(E * E - chi.m1 * chi.m1);
    long long total_trials = 0;

    // 3. Boucle de génération par méthode de réjection
    for (int ev = 1; ev <= n_events; ++ev) {
        double cos_theta = 0.0;
        while (true) {
            ++total_trials;
            cos_theta = dist_cos(rng);
            double u = dist_u(rng);
            if (u <= dsigma_dcostheta(cos_theta, params, chi)) {
                break;
            }
        }

        double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
        double phi = dist_phi(rng);

        double px = p_mag * sin_theta * std::cos(phi);
        double py = p_mag * sin_theta * std::sin(phi);
        double pz = p_mag * cos_theta;

        // Dans le CM, p(chi1-) = -p(chi1+)
        outfile << ev << " "
                << px << " " << py << " " << pz << " " << E << " "
                << -px << " " << -py << " " << -pz << " " << E << "\n";
    }

    outfile.close();

    double efficiency = 100.0 * static_cast<double>(n_events) / static_cast<double>(total_trials);
    std::cout << "Génération terminée : " << n_events << " événements écrits dans '"
              << out_filename << "'.\n"
              << "Efficacité de réjection : " << std::fixed << std::setprecision(2)
              << efficiency << " %\n";

    return 0;
}
