(* demo.sml - WGS-84 geodesy walkthrough: great-circle vs geodesic distance,
   bearings, destination, midpoint, the classic Vincenty test, and a UTM
   projection round-trip. Deterministic: reals are printed with a forced-
   decimal formatter (always a decimal point, leading '-' not '~') so the
   output is byte-identical under MLton and Poly/ML. *)

structure G = Geodesy

fun fmtReal n r =
  let val s = Real.fmt (StringCvt.FIX (SOME n)) r
  in if String.isPrefix "~" s then "-" ^ String.extract (s, 1, NONE) else s end

fun hemiStr G.North = "N" | hemiStr G.South = "S"

val london = { lat = 51.5007, lon = ~0.1246 } : G.point
val jfk    = { lat = 40.6446, lon = ~73.7858 } : G.point

val () = print "London (51.5007, -0.1246) -> JFK (40.6446, -73.7858):\n"
val hav = G.haversine { lat1 = #lat london, lon1 = #lon london,
                        lat2 = #lat jfk, lon2 = #lon jfk }
val () = print ("  haversine distance = " ^ fmtReal 3 hav ^ " m\n")
val () = print ("  Vincenty distance  = "
                ^ fmtReal 3 (G.vincentyDistance (london, jfk)) ^ " m\n")
val () = print ("  initial bearing    = "
                ^ fmtReal 4 (G.initialBearing (london, jfk)) ^ " deg\n")
val () = print ("  final bearing      = "
                ^ fmtReal 4 (G.finalBearing (london, jfk)) ^ " deg\n")
val mp = G.midpoint (london, jfk)
val () = print ("  great-circle midpoint = " ^ fmtReal 5 (#lat mp) ^ ", "
                ^ fmtReal 5 (#lon mp) ^ "\n")
val d = G.destination (london, 90.0, 1000000.0)
val () = print ("  1000 km due east   = " ^ fmtReal 5 (#lat d) ^ ", "
                ^ fmtReal 5 (#lon d) ^ "\n")

val () = print "\nClassic Vincenty test (Flinders Peak -> Buninyong):\n"
val flinders = { lat = ~37.95103342, lon = 144.42486789 } : G.point
val buninyong = { lat = ~37.65282114, lon = 143.92649553 } : G.point
val vi = G.vincentyInverse (flinders, buninyong)
val () = print ("  geodesic distance  = " ^ fmtReal 3 (#distance vi) ^ " m\n")
val () = print ("  initial bearing    = " ^ fmtReal 6 (#initialBearing vi) ^ " deg\n")
val () = print ("  final bearing      = " ^ fmtReal 6 (#finalBearing vi) ^ " deg\n")
val vd = G.vincentyDirect (flinders, #initialBearing vi, #distance vi)
val () = print ("  direct round-trip  = " ^ fmtReal 6 (#lat (#point vd)) ^ ", "
                ^ fmtReal 6 (#lon (#point vd)) ^ "\n")

val () = print "\nUTM projection:\n"
val uj = G.toUtm jfk
val () = print ("  JFK  -> zone " ^ Int.toString (#zone uj) ^ hemiStr (#hemi uj)
                ^ " E " ^ fmtReal 3 (#easting uj)
                ^ " N " ^ fmtReal 3 (#northing uj) ^ "\n")
val uf = G.toUtm flinders
val () = print ("  Flinders -> zone " ^ Int.toString (#zone uf) ^ hemiStr (#hemi uf)
                ^ " E " ^ fmtReal 3 (#easting uf)
                ^ " N " ^ fmtReal 3 (#northing uf) ^ "\n")
val back = G.fromUtm uj
val () = print ("  JFK round-trip from UTM = " ^ fmtReal 6 (#lat back) ^ ", "
                ^ fmtReal 6 (#lon back) ^ "\n")
