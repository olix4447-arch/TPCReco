// geom.cpp - prints the linear map (x, y) -> strip axis [mm] of U, V, W and the time axis.  Usage: geom GEOMETRY.dat
#include <cstdio>
#include "TPCReco/GeometryTPC.h"
int main(int c, char **a) {
    GeometryTPC g(a[1], false);
    bool e;
    for (int d = 0; d < 3; ++d) {
        const double p0 = g.Cartesian2posUVW(0, 0, d, e), px = g.Cartesian2posUVW(10, 0, d, e),
                     py = g.Cartesian2posUVW(0, 10, d, e);
        std::printf("%d %.9g %.9g %.9g n %d first %.9g pitch %.9g reversed %d\n", d, (px - p0) / 10,
                    (py - p0) / 10, p0, g.GetDirNstrips(d), std::get<0>(g.rangeStripDirInMM(d)),
                    g.GetStripPitch(), int(g.IsStripDirReversed(d)));
    }
    std::printf("time %.9g %.9g cage %.6g %.6g v %.6g\n", g.Timecell2pos(0, e), g.GetTimeBinWidth(),
                g.GetDriftCageZmin(), g.GetDriftCageZmax(), g.GetDriftVelocity());
}
