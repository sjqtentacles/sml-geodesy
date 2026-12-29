# sml-geodesy

[![CI](https://github.com/sjqtentacles/sml-geodesy/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-geodesy/actions/workflows/ci.yml)

Geodesy on the **WGS-84** ellipsoid in pure Standard ML: great-circle
(haversine) distance and bearings, **Vincenty** geodesic inverse/direct
solutions, and the **UTM** transverse-Mercator projection. Dependency-free, no
FFI, no threads, no clock, no randomness — the same inputs always produce the
same outputs under **MLton** and **Poly/ML**.

All latitudes/longitudes cross the API in **degrees** (converted to radians
internally); distances are in **metres**; bearings are degrees clockwise from
true north in `[0, 360)`.

- **Great-circle** (spherical, mean radius 6371008.8 m): `haversine`,
  `initialBearing`, `finalBearing`, `destination`, `midpoint`.
- **Geodesic** (ellipsoidal, Vincenty): `vincentyInverse` (distance + initial
  and final bearings, iterative; tolerance `1e-12`, capped at 1000 iterations),
  `vincentyDistance`, and `vincentyDirect`. The inverse does not converge for
  nearly antipodal points; `vincentyInverseChecked` reports whether it did.
- **UTM**: `toUtm` / `fromUtm` (Snyder transverse-Mercator series).

> MGRS encode/decode is **deferred** (noted as a bonus in the build plan): the
> 100 km grid-square lettering and latitude-band tables are sizeable and not
> required for the reference vectors. UTM forms the projection foundation a
> future MGRS layer would build on.

## API

```sml
structure Geodesy : sig
  type point = { lat : real, lon : real }            (* degrees *)
  datatype hemisphere = North | South
  type utm = { zone : int, hemi : hemisphere, easting : real, northing : real }

  val semiMajorAxis : real    (* a = 6378137.0 m      *)
  val flattening    : real    (* f = 1/298.257223563  *)
  val meanRadius    : real    (* R = 6371008.8 m      *)

  val haversine : { lat1:real, lon1:real, lat2:real, lon2:real } -> real
  val initialBearing : point * point -> real
  val finalBearing   : point * point -> real
  val destination : point * real * real -> point      (* point, bearing, dist *)
  val midpoint : point * point -> point

  val vincentyInverse :
    point * point -> { distance:real, initialBearing:real, finalBearing:real }
  val vincentyInverseChecked :
    point * point -> { distance:real, initialBearing:real, finalBearing:real,
                       iterations:int, converged:bool }
  val vincentyDistance : point * point -> real
  val vincentyDirect :
    point * real * real -> { point : point, finalBearing : real }

  val toUtm   : point -> utm
  val fromUtm : utm -> point
end
```

## Example

```sml
val london = { lat = 51.5007, lon = ~0.1246 }
val jfk    = { lat = 40.6446, lon = ~73.7858 }

val d  = Geodesy.haversine { lat1 = #lat london, lon1 = #lon london,
                             lat2 = #lat jfk,    lon2 = #lon jfk }  (* ~5560947 m *)
val s  = Geodesy.vincentyDistance (london, jfk)                    (* ~5575900 m *)
val b  = Geodesy.initialBearing (london, jfk)                      (* ~288.13 deg *)
val u  = Geodesy.toUtm jfk      (* { zone=18, hemi=North, easting=..., ... } *)
val p  = Geodesy.fromUtm u      (* round-trips back to JFK within ~1e-6 deg *)
```

Running [`examples/demo.sml`](examples/demo.sml) with `make example` prints:

```
London (51.5007, -0.1246) -> JFK (40.6446, -73.7858):
  haversine distance = 5560946.887 m
  Vincenty distance  = 5575899.865 m
  initial bearing    = 288.1312 deg
  final bearing      = 231.2315 deg
  great-circle midpoint = 52.29273, -41.18055
  1000 km due east   = 50.62360, 14.13981

Classic Vincenty test (Flinders Peak -> Buninyong):
  geodesic distance  = 54972.271 m
  initial bearing    = 306.868159 deg
  final bearing      = 307.173631 deg
  direct round-trip  = -37.652821, 143.926496

UTM projection:
  JFK  -> zone 18N E 602663.796 N 4500014.132
  Flinders -> zone 55S E 273741.297 N 5796489.776
  JFK round-trip from UTM = 40.644600, -73.785800
```

## Build & test

Requires [MLton](http://mlton.org/) and/or [Poly/ML](https://polyml.org/).

```sh
make test        # build + run the suite under MLton
make test-poly   # run the suite under Poly/ML
make all-tests   # both
make example     # build + run the demo
make clean
```

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-geodesy
smlpkg sync
```

Reference `lib/github.com/sjqtentacles/sml-geodesy/geodesy.mlb` from your own
`.mlb` (MLton / MLKit), or feed `sources.mlb` to `tools/polybuild` (Poly/ML).

## Layout

```
sml.pkg                                       smlpkg manifest
Makefile                                      MLton + Poly/ML targets
.github/workflows/ci.yml                      CI: MLton + Poly/ML (Variant B)
lib/github.com/sjqtentacles/sml-geodesy/
  geodesy.sig    GEODESY signature
  geodesy.sml    haversine + Vincenty + UTM
  sources.mlb    ordered source list
  geodesy.mlb    public basis
examples/
  demo.sml       distances, bearings, Vincenty, UTM
test/
  harness.sml    shared assertion harness
  test.sml       reference vectors (89 checks)
  entry.sml / main.sml
tools/polybuild  Poly/ML build wrapper
```

## Tests

89 deterministic checks against independently-computed reference vectors (all
real comparisons use an epsilon, never `=`):

- **Haversine**: London->JFK = 5560946.887 m (mean radius 6371008.8 m),
  symmetry, one-degree-of-latitude and quarter-equator identities.
- **Bearings**: London->JFK initial bearing 288.131236 deg; cardinal directions
  (N/E/S/W) exact.
- **Destination / midpoint**: 1000 km due east of London; the great-circle
  midpoint is equidistant from both endpoints.
- **Vincenty**: the classic Flinders Peak -> Buninyong test (54972.271 m,
  initial bearing 306.868158 deg, final 307.173656 deg), and a direct/inverse
  round-trip that recovers Buninyong to < 1e-8 deg.
- **UTM**: known eastings/northings (JFK zone 18N, London zone 30N, Flinders
  zone 55S, equator central-meridian = 500000/0) and `toUtm`/`fromUtm`
  round-trips for six points to < 1e-6 deg.

Because the library is real-arithmetic-heavy, CI uses **Variant B** (Poly/ML
5.9.1 built from source) for robustness. Run `make all-tests` to verify
identical output under both compilers.

## License

MIT. See [LICENSE](LICENSE).
