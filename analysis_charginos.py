#!/usr/bin/env python3
# python3 analyze_charginos.py events_phi90.txt -o chargino_phi90.root -p chargino_phi90.pdf
#import ROOT
#
#f = ROOT.TFile.Open("chargino_phi90.root")
#h = f.Get("h_costh_plus")

#h.Draw("HIST E")
import argparse
import math
from array import array
import ROOT


def analyze_charginos(input_file, output_root, output_pdf, batch=True):
  ROOT.gROOT.SetBatch(batch)
  ROOT.gStyle.SetOptStat(1110)

  # 1. Création du fichier ROOT, des histogrammes et du TTree
  fout = ROOT.TFile(output_root, "RECREATE")

  h_pt_plus = ROOT.TH1D(
    "h_pt_plus",
    "Moment transverse #tilde{#chi}_{1}^{+};p_{T} [GeV];Ev#acute{e}nements",
    50, 0.0, 100.0
  )
  h_pt_minus = ROOT.TH1D(
    "h_pt_minus",
    "Moment transverse #tilde{#chi}_{1}^{-};p_{T} [GeV];Ev#acute{e}nements",
    50, 0.0, 100.0
  )
  h_costh_plus = ROOT.TH1D(
    "h_costh_plus",
    "Distribution angulaire #tilde{#chi}_{1}^{+};cos#theta;Ev#acute{e}nements",
    40, -1.0, 1.0
  )
  h_costh_minus = ROOT.TH1D(
    "h_costh_minus",
    "Distribution angulaire #tilde{#chi}_{1}^{-};cos#theta;Ev#acute{e}nements",
    40, -1.0, 1.0
  )

  tree = ROOT.TTree("charginos", "Production e+ e- -> chi1+ chi1-")

  # Buffers pour les branches du TTree
  ev_id = array("i", [0])
  px_p, py_p, pz_p, E_p = array("d", [0.0]), array("d", [0.0]), array("d", [0.0]), array("d", [0.0])
  pt_p, costh_p = array("d", [0.0]), array("d", [0.0])

  px_m, py_m, pz_m, E_m = array("d", [0.0]), array("d", [0.0]), array("d", [0.0]), array("d", [0.0])
  pt_m, costh_m = array("d", [0.0]), array("d", [0.0])

  tree.Branch("ev_id", ev_id, "ev_id/I")
  tree.Branch("px_p", px_p, "px_p/D")
  tree.Branch("py_p", py_p, "py_p/D")
  tree.Branch("pz_p", pz_p, "pz_p/D")
  tree.Branch("E_p", E_p, "E_p/D")
  tree.Branch("pt_p", pt_p, "pt_p/D")
  tree.Branch("costh_p", costh_p, "costh_p/D")

  tree.Branch("px_m", px_m, "px_m/D")
  tree.Branch("py_m", py_m, "py_m/D")
  tree.Branch("pz_m", pz_m, "pz_m/D")
  tree.Branch("E_m", E_m, "E_m/D")
  tree.Branch("pt_m", pt_m, "pt_m/D")
  tree.Branch("costh_m", costh_m, "costh_m/D")

  # 2. Lecture du fichier texte et calcul cinématique
  n_events = 0
  with open(input_file, "r") as infile:
    for line in infile:
      line = line.strip()
      if not line or line.startswith("#"):
        continue

      parts = line.split()
      if len(parts) < 9:
        continue

      ev_id[0] = int(parts[0])
      px_p[0], py_p[0], pz_p[0], E_p[0] = map(float, parts[1:5])
      px_m[0], py_m[0], pz_m[0], E_m[0] = map(float, parts[5:9])

      # Cinématique chi1+
      pt_p[0] = math.hypot(px_p[0], py_p[0])
      p_p = math.hypot(pt_p[0], pz_p[0])
      costh_p[0] = (pz_p[0] / p_p) if p_p > 0.0 else 0.0

      # Cinématique chi1-
      pt_m[0] = math.hypot(px_m[0], py_m[0])
      p_m = math.hypot(pt_m[0], pz_m[0])
      costh_m[0] = (pz_m[0] / p_m) if p_m > 0.0 else 0.0

      h_pt_plus.Fill(pt_p[0])
      h_pt_minus.Fill(pt_m[0])
      h_costh_plus.Fill(costh_p[0])
      h_costh_minus.Fill(costh_m[0])
      tree.Fill()

      n_events += 1

  # 3. Tracé sur un Canvas 2x2
  c = ROOT.TCanvas("c_charginos", "Distributions Charginos", 1000, 800)
  c.Divide(2, 2)

  c.cd(1)
  h_pt_plus.SetLineColor(ROOT.kBlue + 1)
  h_pt_plus.SetLineWidth(2)
  h_pt_plus.Draw("HIST E")

  c.cd(2)
  h_costh_plus.SetLineColor(ROOT.kBlue + 1)
  h_costh_plus.SetLineWidth(2)
  h_costh_plus.SetMinimum(0.0)
  h_costh_plus.Draw("HIST E")

  c.cd(3)
  h_pt_minus.SetLineColor(ROOT.kRed + 1)
  h_pt_minus.SetLineWidth(2)
  h_pt_minus.Draw("HIST E")

  c.cd(4)
  h_costh_minus.SetLineColor(ROOT.kRed + 1)
  h_costh_minus.SetLineWidth(2)
  h_costh_minus.SetMinimum(0.0)
  h_costh_minus.Draw("HIST E")

  c.Update()
  c.SaveAs(output_pdf)

  # 4. Sauvegarde du fichier ROOT
  fout.cd()
  c.Write()
  fout.Write()
  fout.Close()

  print("Traitement terminé : {} événements lus.".format(n_events))
  print("Fichier ROOT généré : {}".format(output_root))
  print("Graphique généré    : {}".format(output_pdf))


if __name__ == "__main__":
  parser = argparse.ArgumentParser(
    description="Analyse PyROOT des événements charginos (pT et cos(theta))."
  )
  parser.add_argument("input_file", nargs="?", default="events_phi90.txt",
                      help="Fichier texte généré par chargino_mc")
  parser.add_argument("-o", "--output-root", default="chargino_analysis.root",
                      help="Fichier ROOT de sortie")
  parser.add_argument("-p", "--output-pdf", default="chargino_distributions.pdf",
                      help="Fichier PDF des distributions")
  parser.add_argument("--interactive", action="store_true",
                      help="Afficher la fenêtre graphique ROOT")
  args = parser.parse_args()

  analyze_charginos(
    args.input_file,
    args.output_root,
    args.output_pdf,
    batch=not args.interactive
  )
