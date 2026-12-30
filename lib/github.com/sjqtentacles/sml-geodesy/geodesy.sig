(* geodesy.sig

   Geodesy on the WGS-84 ellipsoid (and sphere) in pure Standard ML.

   All latitudes/longitudes are in DEGREES at the API boundary (converted to
   radians internally); distances are in METRES; bearings are degrees clockwise
   from true north in [0, 360). A `point` is a {lat, lon} record.

   Two families of calculations:
     * Great-circle (spherical) on a mean-radius sphere: `haversine`,
       `initialBearing`, `finalBearing`, `destination`, `midpoint`.
     * Geodesic (ellipsoidal) via Vincenty's formulae: `vincentyInverse`
       (distance + bearings between two points, iterative), `vincentyDistance`
       (distance only), and `vincentyDirect` (the point reached from a start
       point along a bearing for a distance).

   Plus UTM projection: `toUtm` / `fromUtm` (transverse-Mercator, WGS-84).

   No FFI, threads, clock or randomness: deterministic and identical under
   MLton and Poly/ML. Reals are compared by callers with an epsilon. *)

signature GEODESY =
sig
  type point = { lat : real, lon : real }   (* degrees *)

  datatype hemisphere = North | South

  type utm = { zone : int, hemi : hemisphere, easting : real, northing : real }

  (* WGS-84 ellipsoid parameters and the mean radius used for the sphere. *)
  val semiMajorAxis : real   (* a = 6378137.0 m            *)
  val flattening    : real   (* f = 1/298.257223563        *)
  val meanRadius    : real   (* R = 6371008.8 m (IUGG mean) *)

  (* ---- Great-circle (spherical, mean radius) ---- *)

  (* Great-circle distance in metres between two lat/lon points (degrees). *)
  val haversine : { lat1 : real, lon1 : real, lat2 : real, lon2 : real } -> real

  (* Initial / final bearing (degrees, [0,360)) of the great circle p1 -> p2. *)
  val initialBearing : point * point -> real
  val finalBearing   : point * point -> real

  (* Point reached from `p` on the given initial bearing (deg) after `dist`
     metres along a great circle. *)
  val destination : point * real * real -> point

  (* Great-circle midpoint of two points. *)
  val midpoint : point * point -> point

  (* ---- Geodesic (ellipsoidal, Vincenty) ---- *)

  (* Vincenty inverse: distance (m) and initial/final bearings (deg) of the
     geodesic between two points. Iterative; converges to < 1e-12 rad in
     longitude difference, capped at 1000 iterations. The iteration does not
     converge for nearly antipodal points: the result is then the last iterate,
     whose distance can be 100 km too short, and only
     `vincentyInverseChecked` says so. *)
  val vincentyInverse :
        point * point ->
        { distance : real, initialBearing : real, finalBearing : real }

  (* The same result plus how it was reached. `converged` is false when the
     iteration cap (1000) was hit; the other fields are then not a geodesic. *)
  val vincentyInverseChecked :
        point * point ->
        { distance : real, initialBearing : real, finalBearing : real,
          iterations : int, converged : bool }

  (* Distance only (m), via `vincentyInverse`. *)
  val vincentyDistance : point * point -> real

  (* Vincenty direct: the destination point and final bearing reached from `p`
     along initial bearing (deg) for `dist` metres on the ellipsoid. *)
  val vincentyDirect :
        point * real * real -> { point : point, finalBearing : real }

  (* ---- UTM (WGS-84 transverse Mercator) ---- *)

  (* Project a point to its UTM zone (Norway/Svalbard exceptions not applied).
     A longitude outside [-180, 180] is wrapped into that range first. *)
  val toUtm   : point -> utm
  val fromUtm : utm -> point
end
