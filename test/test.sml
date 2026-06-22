(* Tests for sml-geodesy. Reference vectors are computed independently (in
   Python, double precision) and documented here; the SML implementation must
   match them within an epsilon. Real comparisons always use a tolerance,
   never `=`.

   Key vectors:
     * Haversine London (51.5007,-0.1246) -> JFK (40.6446,-73.7858), with
       mean radius 6371008.8 m -> 5560946.887461 m.
     * Vincenty inverse Flinders Peak -> Buninyong (the classic Vincenty test):
       54972.271 m, initial bearing 306.868158 deg, final 307.173656 deg.
     * UTM round-trips return the original lat/lon within ~1e-6 deg. *)

structure Tests =
struct
  open Harness
  structure G = Geodesy

  fun close name (e, a, eps) = check name (Real.abs (e - a) <= eps)

  (* canonical Vincenty test coordinates (precise, from the original paper) *)
  val flinders = { lat = ~37.95103342, lon = 144.42486789 } : G.point
  val buninyong = { lat = ~37.65282114, lon = 143.92649553 } : G.point

  val london = { lat = 51.5007, lon = ~0.1246 } : G.point
  val jfk    = { lat = 40.6446, lon = ~73.7858 } : G.point

  fun hemiStr G.North = "N" | hemiStr G.South = "S"

  fun runAll () =
    let
      val () = section "WGS-84 parameters"
      val () = close "semiMajorAxis a" (6378137.0, G.semiMajorAxis, 1e~6)
      val () = close "flattening f" (1.0 / 298.257223563, G.flattening, 1e~15)
      val () = close "meanRadius R" (6371008.8, G.meanRadius, 1e~6)

      val () = section "Haversine great-circle distance"
      val dLJ = G.haversine { lat1 = 51.5007, lon1 = ~0.1246,
                              lat2 = 40.6446, lon2 = ~73.7858 }
      val () = close "London->JFK = 5560946.887 m" (5560946.887461, dLJ, 1e~3)
      val () = close "London->JFK ~ 5.56e6 m (sanity)" (5560946.887461, dLJ, 1000.0)
      val () = close "symmetric (JFK->London equal)"
                 (dLJ, G.haversine { lat1 = 40.6446, lon1 = ~73.7858,
                                     lat2 = 51.5007, lon2 = ~0.1246 }, 1e~6)
      val () = close "zero distance same point"
                 (0.0, G.haversine { lat1 = 10.0, lon1 = 20.0,
                                     lat2 = 10.0, lon2 = 20.0 }, 1e~9)
      (* one degree of latitude along a meridian ~ pi/180 * R *)
      val () = close "1 deg latitude = R*pi/180"
                 (G.meanRadius * Math.pi / 180.0,
                  G.haversine { lat1 = 0.0, lon1 = 0.0, lat2 = 1.0, lon2 = 0.0 },
                  1e~6)
      (* quarter great circle equator: 90 deg -> R*pi/2 *)
      val () = close "equator 0..90 deg = R*pi/2"
                 (G.meanRadius * Math.pi / 2.0,
                  G.haversine { lat1 = 0.0, lon1 = 0.0, lat2 = 0.0, lon2 = 90.0 },
                  1e~3)

      val () = section "Bearings"
      val () = close "initial bearing London->JFK = 288.131236"
                 (288.131236, G.initialBearing (london, jfk), 1e~4)
      val () = close "due north" (0.0,
                 G.initialBearing ({lat=0.0,lon=0.0}, {lat=10.0,lon=0.0}), 1e~9)
      val () = close "due east at equator" (90.0,
                 G.initialBearing ({lat=0.0,lon=0.0}, {lat=0.0,lon=10.0}), 1e~9)
      val () = close "due south" (180.0,
                 G.initialBearing ({lat=10.0,lon=0.0}, {lat=0.0,lon=0.0}), 1e~9)
      val () = close "due west at equator" (270.0,
                 G.initialBearing ({lat=0.0,lon=10.0}, {lat=0.0,lon=0.0}), 1e~9)
      val () = check "final bearing in [0,360)"
                 (let val fb = G.finalBearing (london, jfk)
                  in fb >= 0.0 andalso fb < 360.0 end)

      val () = section "Destination + midpoint (great circle)"
      val d1 = G.destination (london, 90.0, 1000000.0)
      val () = close "destination lat = 50.623603" (50.623603, #lat d1, 1e~5)
      val () = close "destination lon = 14.139813" (14.139813, #lon d1, 1e~5)
      (* destination then back along reverse bearing returns near start *)
      val () = close "destination distance check"
                 (1000000.0,
                  G.haversine { lat1 = #lat london, lon1 = #lon london,
                                lat2 = #lat d1, lon2 = #lon d1 }, 1e~3)
      val mp = G.midpoint (london, jfk)
      val () = close "midpoint lat = 52.292729" (52.292729, #lat mp, 1e~5)
      val () = close "midpoint lon = -41.180553" (~41.180553, #lon mp, 1e~5)
      (* midpoint is ~equidistant from both endpoints *)
      val dA = G.haversine { lat1 = #lat london, lon1 = #lon london,
                             lat2 = #lat mp, lon2 = #lon mp }
      val dB = G.haversine { lat1 = #lat jfk, lon1 = #lon jfk,
                             lat2 = #lat mp, lon2 = #lon mp }
      val () = close "midpoint equidistant" (dA, dB, 1e~3)

      val () = section "Vincenty inverse (canonical test)"
      val vi = G.vincentyInverse (flinders, buninyong)
      val () = close "distance = 54972.271 m" (54972.271, #distance vi, 1e~3)
      val () = close "initial bearing = 306.868158 deg"
                 (306.86815833, #initialBearing vi, 1e~5)
      val () = close "final bearing = 307.173656 deg"
                 (307.17365556, #finalBearing vi, 1e~4)
      val () = close "vincentyDistance agrees"
                 (#distance vi, G.vincentyDistance (flinders, buninyong), 1e~9)
      (* Vincenty London->JFK is close to (but not equal to) haversine *)
      val () = close "Vincenty London->JFK = 5575899.865 m"
                 (5575899.865209, G.vincentyDistance (london, jfk), 1e~2)
      val () = close "Vincenty coincident points = 0"
                 (0.0, G.vincentyDistance ({lat=1.0,lon=2.0}, {lat=1.0,lon=2.0}),
                  1e~6)

      val () = section "Vincenty direct (round-trips inverse)"
      val vd = G.vincentyDirect (flinders, #initialBearing vi, #distance vi)
      val () = close "direct returns Buninyong lat"
                 (#lat buninyong, #lat (#point vd), 1e~8)
      val () = close "direct returns Buninyong lon"
                 (#lon buninyong, #lon (#point vd), 1e~8)
      val () = close "direct final bearing = inverse final bearing"
                 (#finalBearing vi, #finalBearing vd, 1e~6)

      val () = section "UTM projection: known reference values"
      val uj = G.toUtm jfk
      val () = checkInt "JFK zone = 18" (18, #zone uj)
      val () = checkString "JFK hemisphere N" ("N", hemiStr (#hemi uj))
      val () = close "JFK easting = 602663.7965" (602663.7965, #easting uj, 1e~3)
      val () = close "JFK northing = 4500014.1321" (4500014.1321, #northing uj, 1e~3)
      val ul = G.toUtm london
      val () = checkInt "London zone = 30" (30, #zone ul)
      val () = close "London easting = 699567.5396" (699567.5396, #easting ul, 1e~3)
      val () = close "London northing = 5709427.5630" (5709427.5630, #northing ul, 1e~3)
      val uf = G.toUtm flinders
      val () = checkInt "Flinders zone = 55" (55, #zone uf)
      val () = checkString "Flinders hemisphere S" ("S", hemiStr (#hemi uf))
      val () = close "Flinders easting = 273741.2967" (273741.2967, #easting uf, 1e~3)
      val () = close "Flinders northing = 5796489.7763" (5796489.7763, #northing uf, 1e~3)
      (* equator on a central meridian: easting 500000, northing 0 *)
      val ue = G.toUtm { lat = 0.0, lon = 3.0 }
      val () = checkInt "equator(3E) zone = 31" (31, #zone ue)
      val () = close "equator easting = 500000" (500000.0, #easting ue, 1e~4)
      val () = close "equator northing = 0" (0.0, #northing ue, 1e~4)

      val () = section "UTM round-trips (toUtm then fromUtm)"
      fun roundtrip (p : G.point) name =
        let val q = G.fromUtm (G.toUtm p)
        in close (name ^ " lat") (#lat p, #lat q, 1e~6);
           close (name ^ " lon") (#lon p, #lon q, 1e~6)
        end
      val () = roundtrip jfk "JFK"
      val () = roundtrip london "London"
      val () = roundtrip flinders "Flinders"
      val () = roundtrip { lat = 0.0, lon = 3.0 } "equator"
      val () = roundtrip { lat = 60.0, lon = 24.94 } "Helsinki"
      val () = roundtrip { lat = ~33.8688, lon = 151.2093 } "Sydney"
    in
      Harness.run ()
    end

  val run = runAll
end
