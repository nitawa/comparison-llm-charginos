// chargino_gen.cpp
// Generateur Monte-Carlo (methode de rejection) pour e+ e- -> chi_i^- chi_j^+
// dans le MSSM avec parametre mu complexe : mu = |mu| exp(i phi_mu), M2 reel.
//
// Processus a l'arbre : gamma et Z en voie s, sneutrino electronique en voie t.
// Formalisme des charges bilineaires (Choi, Djouadi, Dreiner, Kalinowski, Zerwas,
// hep-ph/9806279, hep-ph/9812236), valable pour U, V complexes :
//
//   T = e^2/s Q_ab [vbar(e+) g^mu P_a u(e-)] [ubar(chi_i^-) g_mu P_b v(chi_j^+)]
//
//   dsigma/dcos(theta) = pi alpha^2 /(2 s) * sqrt(lam) *
//        { [1 - (mui^2 - muj^2)^2 + lam cos^2] Q1 + 4 mui muj Q2 + 2 sqrt(lam) cos Q3 }
//
// theta = angle entre e- et chi_i^- dans le referentiel du centre de masse,
// axe z = direction du faisceau e-.
//
// Matrice de masse (convention Haber-Kane) :
//   X = | M2              sqrt2 MW sinb |
//       | sqrt2 MW cosb   mu            |
//   U* X V^dagger = diag(m1, m2), 0 < m1 < m2.
//
// Compilation : g++ -O2 -std=c++17 -o chargino_gen chargino_gen.cpp
// Exemple     : ./chargino_gen --n 1000 --seed 12345 --phi-deg 90 --out evts.txt

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

using cd = std::complex<double>;

// ---------------------------------------------------------------- constantes SM
namespace sm {
const double MZ      = 91.1876;       // GeV
const double GZ      = 2.4952;        // GeV
const double MW      = 80.42;         // GeV
const double SW2     = 0.2312;        // sin^2 theta_W
const double CW2     = 1.0 - SW2;
const double ALPHA   = 1.0 / 128.0;   // alpha(MZ)
const double GEV2PB  = 0.389379e9;    // GeV^-2 -> pb
}

// ---------------------------------------------------------------- parametres
struct Params {
    long   nev    = 1000;
    unsigned long long seed = 12345;
    std::string out = "charginos.txt";
    double sqrts  = 189.0;    // GeV (echantillon DELPHI 189 GeV)
    double M2     = 100.0;    // GeV
    double absmu  = 150.0;    // GeV
    double phi    = 0.0;      // phase de mu (rad)
    double tanb   = 2.0;
    double msnu   = 150.0;    // masse du sneutrino electronique (GeV)
    int    i      = 1;        // chi_i^-
    int    j      = 1;        // chi_j^+
};

static void usage(const char* p) {
    std::cerr <<
    "Usage: " << p << " [options]\n"
    "  --n N          nombre d'evenements (defaut 1000)\n"
    "  --seed S       graine du generateur aleatoire (defaut 12345)\n"
    "  --out F        fichier de sortie (defaut charginos.txt)\n"
    "  --sqrts E      energie dans le CM en GeV (defaut 189)\n"
    "  --M2 x         M2 en GeV (defaut 100)\n"
    "  --mu x         |mu| en GeV (defaut 150)\n"
    "  --phi x        phase de mu en radians (defaut 0)\n"
    "  --phi-deg x    phase de mu en degres\n"
    "  --phi-pi x     phase de mu en unites de pi\n"
    "  --tanb x       tan(beta) (defaut 2)\n"
    "  --msnu x       masse du sneutrino electronique en GeV (defaut 150)\n"
    "  --i k, --j l   produit chi_k^- chi_l^+ (k,l = 1 ou 2 ; defaut 1 1)\n";
}

static Params parse(int argc, char** argv) {
    Params P;
    for (int a = 1; a < argc; ++a) {
        std::string k = argv[a];
        if (k == "-h" || k == "--help") { usage(argv[0]); std::exit(0); }
        if (a + 1 >= argc) { usage(argv[0]); throw std::runtime_error("valeur manquante pour " + k); }
        std::string v = argv[++a];
        if      (k == "--n")       P.nev   = std::stol(v);
        else if (k == "--seed")    P.seed  = std::stoull(v);
        else if (k == "--out")     P.out   = v;
        else if (k == "--sqrts")   P.sqrts = std::stod(v);
        else if (k == "--M2")      P.M2    = std::stod(v);
        else if (k == "--mu")      P.absmu = std::stod(v);
        else if (k == "--phi")     P.phi   = std::stod(v);
        else if (k == "--phi-deg") P.phi   = std::stod(v) * M_PI / 180.0;
        else if (k == "--phi-pi")  P.phi   = std::stod(v) * M_PI;
        else if (k == "--tanb")    P.tanb  = std::stod(v);
        else if (k == "--msnu")    P.msnu  = std::stod(v);
        else if (k == "--i")       P.i     = std::stoi(v);
        else if (k == "--j")       P.j     = std::stoi(v);
        else { usage(argv[0]); throw std::runtime_error("option inconnue " + k); }
    }
    if (P.i < 1 || P.i > 2 || P.j < 1 || P.j > 2) throw std::runtime_error("i et j doivent valoir 1 ou 2");
    if (P.nev <= 0) throw std::runtime_error("--n doit etre > 0");
    return P;
}

// ---------------------------------------------------------------- secteur chargino
struct Chargino {
    double m[2];      // masses m1 < m2
    cd U[2][2], V[2][2];
    double unitarity_err, diag_err;
};

// Vecteur propre normalise d'une matrice hermitienne 2x2 [[p,q],[q*,r]] pour la valeur propre l
static void eigvec(double p, cd q, double r, double l, cd e[2]) {
    cd a0 = q,               a1 = l - p;          // de la 1re ligne
    cd b0 = l - r,           b1 = std::conj(q);   // de la 2e ligne
    double na = std::norm(a0) + std::norm(a1);
    double nb = std::norm(b0) + std::norm(b1);
    if (na >= nb && na > 0) { double n = std::sqrt(na); e[0] = a0 / n; e[1] = a1 / n; }
    else if (nb > 0)        { double n = std::sqrt(nb); e[0] = b0 / n; e[1] = b1 / n; }
    else                    { e[0] = 1; e[1] = 0; }
}

static Chargino diagonalize(const Params& P) {
    const double b = std::atan(P.tanb);
    const cd mu = std::polar(P.absmu, P.phi);
    cd X[2][2] = {{P.M2,                       std::sqrt(2.0) * sm::MW * std::sin(b)},
                  {std::sqrt(2.0) * sm::MW * std::cos(b), mu}};

    // A = X^dagger X (hermitienne) ; V A V^dagger = diag(m^2)
    cd A[2][2];
    for (int r = 0; r < 2; ++r)
        for (int c = 0; c < 2; ++c) {
            A[r][c] = 0;
            for (int k = 0; k < 2; ++k) A[r][c] += std::conj(X[k][r]) * X[k][c];
        }
    double p = A[0][0].real(), rr = A[1][1].real();
    cd q = A[0][1];
    double h = 0.5 * (p + rr), d = std::sqrt(0.25 * (p - rr) * (p - rr) + std::norm(q));
    double l[2] = {h - d, h + d};

    Chargino C;
    for (int k = 0; k < 2; ++k) {
        if (l[k] <= 0) throw std::runtime_error("masse de chargino nulle ou negative");
        C.m[k] = std::sqrt(l[k]);
        cd e[2];
        eigvec(p, q, rr, l[k], e);
        for (int n = 0; n < 2; ++n) C.V[k][n] = std::conj(e[n]);   // ligne k de V = e_k^dagger
    }

    // U* = D V X^-1
    cd det = X[0][0] * X[1][1] - X[0][1] * X[1][0];
    if (std::abs(det) < 1e-12) throw std::runtime_error("matrice de masse singuliere");
    cd Xi[2][2] = {{ X[1][1] / det, -X[0][1] / det},
                   {-X[1][0] / det,  X[0][0] / det}};
    for (int k = 0; k < 2; ++k)
        for (int n = 0; n < 2; ++n) {
            cd s = 0;
            for (int l2 = 0; l2 < 2; ++l2) s += C.V[k][l2] * Xi[l2][n];
            C.U[k][n] = std::conj(C.m[k] * s);
        }

    // controles : U, V unitaires et U* X V^dagger diagonale reelle
    C.unitarity_err = 0; C.diag_err = 0;
    for (int r = 0; r < 2; ++r)
        for (int c = 0; c < 2; ++c) {
            cd uu = 0, vv = 0, md = 0;
            for (int k = 0; k < 2; ++k) {
                uu += C.U[r][k] * std::conj(C.U[c][k]);
                vv += C.V[r][k] * std::conj(C.V[c][k]);
            }
            for (int k = 0; k < 2; ++k)
                for (int l2 = 0; l2 < 2; ++l2)
                    md += std::conj(C.U[r][k]) * X[k][l2] * std::conj(C.V[c][l2]);
            double id = (r == c) ? 1.0 : 0.0;
            C.unitarity_err = std::max({C.unitarity_err, std::abs(uu - id), std::abs(vv - id)});
            C.diag_err = std::max(C.diag_err, std::abs(md - ((r == c) ? cd(C.m[r]) : cd(0))));
        }
    return C;
}

// ---------------------------------------------------------------- section efficace
struct Xsec {
    const Params& P;
    const Chargino& C;
    int i, j;            // indices 0-based
    double s, mi, mj, lam, sql;

    Xsec(const Params& p, const Chargino& c) : P(p), C(c), i(p.i - 1), j(p.j - 1) {
        s  = P.sqrts * P.sqrts;
        mi = C.m[i]; mj = C.m[j];
        double a = mi * mi / s, b = mj * mj / s;
        lam = 1 + a * a + b * b - 2 * a - 2 * b - 2 * a * b;
        sql = lam > 0 ? std::sqrt(lam) : 0;
    }
    bool open() const { return P.sqrts > mi + mj && lam > 0; }

    // dsigma / dcos(theta) en pb
    double operator()(double c) const {
        using namespace sm;
        const double dij = (i == j) ? 1.0 : 0.0;
        const double t   = 0.5 * (mi * mi + mj * mj - s + s * sql * c);
        const cd     DZ  = s / cd(s - MZ * MZ, MZ * GZ);
        const double Dnu = s / (t - P.msnu * P.msnu);
        const double gL = -0.5 + SW2, gR = SW2;

        const cd aL = -(C.U[i][0] * std::conj(C.U[j][0]) + 0.5 * C.U[i][1] * std::conj(C.U[j][1]) - SW2 * dij);
        const cd aR = -(std::conj(C.V[i][0]) * C.V[j][0] + 0.5 * std::conj(C.V[i][1]) * C.V[j][1] - SW2 * dij);
        const cd k  = DZ / (SW2 * CW2);

        const cd QLL = dij + k * gL * aL;
        const cd QLR = dij + k * gL * aR + Dnu * std::conj(C.V[i][0]) * C.V[j][0] / (2.0 * SW2);
        const cd QRL = dij + k * gR * aL;
        const cd QRR = dij + k * gR * aR;

        const double Q1 = 0.25 * (std::norm(QRR) + std::norm(QLL) + std::norm(QRL) + std::norm(QLR));
        const double Q2 = 0.5  * std::real(QRR * std::conj(QRL) + QLL * std::conj(QLR));
        const double Q3 = 0.25 * (std::norm(QRR) + std::norm(QLL) - std::norm(QRL) - std::norm(QLR));

        const double ui2 = mi * mi / s, uj2 = mj * mj / s;
        const double br  = (1 - (ui2 - uj2) * (ui2 - uj2) + lam * c * c) * Q1
                         + 4 * std::sqrt(ui2 * uj2) * Q2
                         + 2 * sql * c * Q3;
        return M_PI * ALPHA * ALPHA / (2 * s) * sql * br * GEV2PB;
    }

    double total(int n = 2000) const {            // Simpson
        double h = 2.0 / n, sum = (*this)(-1) + (*this)(1);
        for (int k = 1; k < n; ++k) sum += (k % 2 ? 4 : 2) * (*this)(-1 + k * h);
        return sum * h / 3;
    }
};

// ---------------------------------------------------------------- main
int main(int argc, char** argv) {
    try {
        const Params P = parse(argc, argv);
        const Chargino C = diagonalize(P);
        const Xsec f(P, C);
        if (!f.open()) {
            std::cerr << "Seuil non atteint : m" << P.i << " + m" << P.j << " = "
                      << C.m[P.i - 1] + C.m[P.j - 1] << " GeV > sqrt(s) = " << P.sqrts << " GeV\n";
            return 1;
        }

        // majorant de dsigma/dcos par balayage + marge de securite
        double fmax = 0;
        for (int k = 0; k <= 4000; ++k) {
            double v = f(-1 + 2.0 * k / 4000);
            if (v < 0) throw std::runtime_error("dsigma/dcos negative : incoherence");
            fmax = std::max(fmax, v);
        }
        fmax *= 1.05;
        const double sigma = f.total();

        std::mt19937_64 rng(P.seed);
        std::uniform_real_distribution<double> U01(0.0, 1.0);

        const double s = f.s, mi = f.mi, mj = f.mj;
        const double Ei = (s + mi * mi - mj * mj) / (2 * P.sqrts);
        const double Ej = (s + mj * mj - mi * mi) / (2 * P.sqrts);
        const double pp = 0.5 * P.sqrts * f.sql;

        std::ofstream out(P.out);
        if (!out) throw std::runtime_error("impossible d'ouvrir " + P.out);
        out << std::setprecision(8);
        out << "# e+ e- -> chi" << P.i << "^- chi" << P.j << "^+   (gamma, Z en voie s ; snu_e en voie t)\n"
            << "# sqrt(s) = " << P.sqrts << " GeV  M2 = " << P.M2 << "  |mu| = " << P.absmu
            << "  phi_mu = " << P.phi << " rad (" << P.phi * 180 / M_PI << " deg)"
            << "  tan(beta) = " << P.tanb << "  m(snu) = " << P.msnu << " GeV\n"
            << "# m(chi1+-) = " << C.m[0] << " GeV   m(chi2+-) = " << C.m[1] << " GeV\n";
        for (int r = 0; r < 2; ++r)
            out << "# U[" << r + 1 << "] = " << C.U[r][0] << " " << C.U[r][1]
                << "    V[" << r + 1 << "] = " << C.V[r][0] << " " << C.V[r][1] << "\n";
        out << "# controle diagonalisation : |UU^+ - 1| = " << C.unitarity_err
            << "  |U*XV^+ - D| = " << C.diag_err << "\n"
            << "# sigma = " << sigma << " pb\n"
            << "# seed = " << P.seed << "  N = " << P.nev << "\n"
            << "# repere du CM, axe z = faisceau e-, unites GeV\n"
            << "# evt  px- py- pz- E- (chi" << P.i << "^-)   px+ py+ pz+ E+ (chi" << P.j << "^+)\n";

        long ntry = 0, nacc = 0;
        double fmax_seen = 0;
        while (nacc < P.nev) {
            ++ntry;
            const double c = -1 + 2 * U01(rng);
            const double v = f(c);
            fmax_seen = std::max(fmax_seen, v);
            if (U01(rng) * fmax > v) continue;          // rejet
            const double ph = 2 * M_PI * U01(rng);     // azimut uniforme
            const double sn = std::sqrt(std::max(0.0, 1 - c * c));
            const double px = pp * sn * std::cos(ph), py = pp * sn * std::sin(ph), pz = pp * c;
            ++nacc;
            out << nacc << " "
                << px << " " << py << " " << pz << " " << Ei << "   "
                << -px << " " << -py << " " << -pz << " " << Ej << "\n";
        }
        if (fmax_seen > fmax)
            std::cerr << "ATTENTION : majorant depasse (" << fmax_seen << " > " << fmax << ")\n";

        std::cout << "m(chi1) = " << C.m[0] << " GeV, m(chi2) = " << C.m[1] << " GeV\n"
                  << "sigma(e+e- -> chi" << P.i << "- chi" << P.j << "+) = " << sigma << " pb\n"
                  << nacc << " evenements ecrits dans " << P.out
                  << " (efficacite de rejection " << double(nacc) / ntry << ")\n";
    } catch (const std::exception& e) {
        std::cerr << "Erreur : " << e.what() << "\n";
        return 1;
    }
    return 0;
}
