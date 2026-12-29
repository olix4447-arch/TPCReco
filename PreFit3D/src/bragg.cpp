// bragg.cpp - mean energy loss of alpha and 12C against the residual range (distance to the end of the track, along the line start - stop).  Usage: bragg OUT.txt FILE.root...
// columns: Z  residual [mm]  dE/dx [MeV/mm]  tracks       and lines "R Z E range" (one per track)
#include <cstdio>
#include <TFile.h>
#include <TTree.h>
#include "TPCReco/SimEvent.h"
int main(int c, char **a) {
    const int N = 400;
    const double w = 0.2;
    std::vector<double> e[2], n[2];
    for (int k = 0; k < 2; ++k) {
        e[k].assign(N, 0);
        n[k].assign(N, 0);
    }
    FILE *o = std::fopen(a[1], "w");
    for (int i = 2; i < c; ++i) {
        TFile f(a[i]);
        auto *t = (TTree *)f.Get("TPCData");
        if (t->GetBranch("Event")) {
            t->SetBranchStatus("Event", 0);
            t->SetBranchStatus("my*", 0);
        }
        SimEvent *ev = nullptr;
        t->SetBranchAddress("SimEvent", &ev);
        for (long j = 0; j < t->GetEntries(); ++j) {
            t->GetEntry(j);
            for (auto &tr : ev->GetTracks()) {
                const int z = tr.GetPrimaryParticle().GetZ(), k = z == 2 ? 0 : z == 6 ? 1 : -1;
                if (k < 0)
                    continue;
                const TVector3 s = tr.GetStart(), d = tr.GetStop() - s;
                const double L = d.Mag();
                if (L < 0.5)
                    continue;
                const TVector3 u = d.Unit();
                double tot = 0;
                for (auto &h : tr.GetHits()) {
                    tot += h.GetEnergy();
                    const double r = L - (h.GetPosition() - s).Dot(u);
                    const int b = int(std::floor((r + 4) / w));
                    if (b >= 0 && b < N)
                        e[k][b] += h.GetEnergy();
                }
                for (int b = 0; b < N && (b + .5) * w - 4 < L; ++b)
                    n[k][b] += 1;
                std::fprintf(o, "R %d %.5f %.4f %.5f\n", z,
                             tr.GetPrimaryParticle().GetKineticEnergy(), L, tot);
            }
        }
    }
    for (int k = 0; k < 2; ++k)
        for (int b = 0; b < N; ++b)
            if (n[k][b] > 20)
                std::fprintf(o, "%d %.2f %.6g %.0f\n", k ? 6 : 2, (b + .5) * w - 4,
                             e[k][b] / n[k][b] / w, n[k][b]);
    std::fclose(o);
}
