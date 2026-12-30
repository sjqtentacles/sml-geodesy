(* geodesy.sml

   WGS-84 geodesy: great-circle (haversine) helpers, Vincenty inverse/direct
   geodesics, and the UTM transverse-Mercator projection (Snyder series).

   Angles cross the API in degrees and are converted to radians internally.
   All computation is pure; the only iteration (Vincenty) is bounded. *)

structure Geodesy :> GEODESY =
struct

  type point = { lat : real, lon : real }
  datatype hemisphere = North | South
  type utm = { zone : int, hemi : hemisphere, easting : real, northing : real }

  val pi = Math.pi

  (* WGS-84 *)
  val semiMajorAxis = 6378137.0
  val flattening    = 1.0 / 298.257223563
  val meanRadius    = 6371008.8

  val a = semiMajorAxis
  val f = flattening
  val b = a * (1.0 - f)

  fun rad d = d * pi / 180.0
  fun deg r = r * 180.0 / pi
  fun sq (x : real) = x * x

  (* normalise a bearing to [0, 360) degrees. Adding 360 to a tiny negative
     remainder rounds to 360 itself, which is direction 0. *)
  fun norm360 d =
    let
      val m = Real.rem (d, 360.0)
      val m = if m < 0.0 then m + 360.0 else m
    in if m >= 360.0 then 0.0 else m end

  (* wrap a longitude to [-180, 180) degrees *)
  fun wrap180 d = norm360 (d + 180.0) - 180.0

  (* ---------------- Great-circle (spherical) ---------------- *)

  fun haversine { lat1, lon1, lat2, lon2 } =
    let
      val p1 = rad lat1
      val p2 = rad lat2
      val dphi = rad (lat2 - lat1)
      val dlam = rad (lon2 - lon1)
      val h = sq (Math.sin (dphi / 2.0))
              + Math.cos p1 * Math.cos p2 * sq (Math.sin (dlam / 2.0))
      (* rounding can push h just past 1 for antipodal points *)
      val h = if h > 1.0 then 1.0 else if h < 0.0 then 0.0 else h
      val c = 2.0 * Math.atan2 (Math.sqrt h, Math.sqrt (1.0 - h))
    in meanRadius * c end

  fun initialBearing ({ lat = la1, lon = lo1 }, { lat = la2, lon = lo2 }) =
    let
      val p1 = rad la1
      val p2 = rad la2
      val dlam = rad (lo2 - lo1)
      val y = Math.sin dlam * Math.cos p2
      val x = Math.cos p1 * Math.sin p2
              - Math.sin p1 * Math.cos p2 * Math.cos dlam
    in norm360 (deg (Math.atan2 (y, x))) end

  fun finalBearing (p1, p2) =
    norm360 (initialBearing (p2, p1) + 180.0)

  fun destination ({ lat, lon }, bearing, dist) =
    let
      val d = dist / meanRadius
      val p1 = rad lat
      val l1 = rad lon
      val t = rad bearing
      val p2 = Math.asin (Math.sin p1 * Math.cos d
                          + Math.cos p1 * Math.sin d * Math.cos t)
      val l2 = l1 + Math.atan2 (Math.sin t * Math.sin d * Math.cos p1,
                                Math.cos d - Math.sin p1 * Math.sin p2)
    in { lat = deg p2, lon = wrap180 (deg l2) } end

  fun midpoint ({ lat = la1, lon = lo1 }, { lat = la2, lon = lo2 }) =
    let
      val p1 = rad la1
      val p2 = rad la2
      val l1 = rad lo1
      val dlam = rad (lo2 - lo1)
      val bx = Math.cos p2 * Math.cos dlam
      val by = Math.cos p2 * Math.sin dlam
      val pm = Math.atan2 (Math.sin p1 + Math.sin p2,
                           Math.sqrt (sq (Math.cos p1 + bx) + sq by))
      val lm = l1 + Math.atan2 (by, Math.cos p1 + bx)
    in { lat = deg pm, lon = wrap180 (deg lm) } end

  (* ---------------- Vincenty (ellipsoidal) ---------------- *)

  val vincentyTol  = 1.0e~12
  val vincentyIter = 1000

  fun vincentyInverseChecked ({ lat = la1, lon = lo1 }, { lat = la2, lon = lo2 }) =
    let
      val capL = rad (lo2 - lo1)
      val u1 = Math.atan ((1.0 - f) * Math.tan (rad la1))
      val u2 = Math.atan ((1.0 - f) * Math.tan (rad la2))
      val sinU1 = Math.sin u1 and cosU1 = Math.cos u1
      val sinU2 = Math.sin u2 and cosU2 = Math.cos u2

      (* iterate lambda; carry forward the trig results at convergence *)
      fun loop (lambda, n) =
        let
          val sinL = Math.sin lambda
          val cosL = Math.cos lambda
          val sinSigma =
            Math.sqrt (sq (cosU2 * sinL)
                       + sq (cosU1 * sinU2 - sinU1 * cosU2 * cosL))
          val cosSigma = sinU1 * sinU2 + cosU1 * cosU2 * cosL
          val sigma = Math.atan2 (sinSigma, cosSigma)
          val sinAlpha = if Real.== (sinSigma, 0.0) then 0.0
                         else cosU1 * cosU2 * sinL / sinSigma
          val cosSqAlpha = 1.0 - sq sinAlpha
          val cos2SigmaM = if Real.== (cosSqAlpha, 0.0) then 0.0
                           else cosSigma - 2.0 * sinU1 * sinU2 / cosSqAlpha
          val cc = f / 16.0 * cosSqAlpha * (4.0 + f * (4.0 - 3.0 * cosSqAlpha))
          val lambda' =
            capL + (1.0 - cc) * f * sinAlpha
                   * (sigma + cc * sinSigma
                              * (cos2SigmaM + cc * cosSigma
                                 * (~1.0 + 2.0 * sq cos2SigmaM)))
          val converged = Real.abs (lambda' - lambda) < vincentyTol
        in
          if converged orelse n >= vincentyIter
          then { sinSigma = sinSigma, cosSigma = cosSigma, sigma = sigma,
                 cosSqAlpha = cosSqAlpha, cos2SigmaM = cos2SigmaM,
                 sinL = sinL, cosL = cosL,
                 iterations = n, converged = converged }
          else loop (lambda', n + 1)
        end

      val { sinSigma, cosSigma, sigma, cosSqAlpha, cos2SigmaM, sinL, cosL,
            iterations, converged } =
        loop (capL, 0)

      val uSq = cosSqAlpha * (a * a - b * b) / (b * b)
      val capA = 1.0 + uSq / 16384.0
                 * (4096.0 + uSq * (~768.0 + uSq * (320.0 - 175.0 * uSq)))
      val capB = uSq / 1024.0
                 * (256.0 + uSq * (~128.0 + uSq * (74.0 - 47.0 * uSq)))
      val deltaSigma =
        capB * sinSigma
        * (cos2SigmaM + capB / 4.0
           * (cosSigma * (~1.0 + 2.0 * sq cos2SigmaM)
              - capB / 6.0 * cos2SigmaM * (~3.0 + 4.0 * sq sinSigma)
                * (~3.0 + 4.0 * sq cos2SigmaM)))
      val s = b * capA * (sigma - deltaSigma)
      val alpha1 = Math.atan2 (cosU2 * sinL,
                               cosU1 * sinU2 - sinU1 * cosU2 * cosL)
      val alpha2 = Math.atan2 (cosU1 * sinL,
                               ~sinU1 * cosU2 + cosU1 * sinU2 * cosL)
    in
      { distance = s,
        initialBearing = norm360 (deg alpha1),
        finalBearing = norm360 (deg alpha2),
        iterations = iterations,
        converged = converged }
    end

  fun vincentyInverse (p1, p2) =
    let
      val { distance, initialBearing, finalBearing, ... } =
        vincentyInverseChecked (p1, p2)
    in
      { distance = distance, initialBearing = initialBearing,
        finalBearing = finalBearing }
    end

  fun vincentyDistance (p1, p2) = #distance (vincentyInverse (p1, p2))

  fun vincentyDirect ({ lat = la1, lon = lo1 }, bearing, dist) =
    let
      val alpha1 = rad bearing
      val u1 = Math.atan ((1.0 - f) * Math.tan (rad la1))
      val sinU1 = Math.sin u1 and cosU1 = Math.cos u1
      val sigma1 = Math.atan2 (Math.tan u1, Math.cos alpha1)
      val sinAlpha = cosU1 * Math.sin alpha1
      val cosSqAlpha = 1.0 - sq sinAlpha
      val uSq = cosSqAlpha * (a * a - b * b) / (b * b)
      val capA = 1.0 + uSq / 16384.0
                 * (4096.0 + uSq * (~768.0 + uSq * (320.0 - 175.0 * uSq)))
      val capB = uSq / 1024.0
                 * (256.0 + uSq * (~128.0 + uSq * (74.0 - 47.0 * uSq)))
      val sigma0 = dist / (b * capA)

      fun loop (sigma, n) =
        let
          val cos2SigmaM = Math.cos (2.0 * sigma1 + sigma)
          val sinSigma = Math.sin sigma
          val cosSigma = Math.cos sigma
          val deltaSigma =
            capB * sinSigma
            * (cos2SigmaM + capB / 4.0
               * (cosSigma * (~1.0 + 2.0 * sq cos2SigmaM)
                  - capB / 6.0 * cos2SigmaM * (~3.0 + 4.0 * sq sinSigma)
                    * (~3.0 + 4.0 * sq cos2SigmaM)))
          val sigma' = dist / (b * capA) + deltaSigma
        in
          if (Real.abs (sigma' - sigma) < vincentyTol) orelse (n >= vincentyIter)
          then { sigma = sigma', cos2SigmaM = cos2SigmaM,
                 sinSigma = Math.sin sigma', cosSigma = Math.cos sigma' }
          else loop (sigma', n + 1)
        end

      val { sigma, cos2SigmaM, sinSigma, cosSigma } = loop (sigma0, 0)

      val tmp = sinU1 * sinSigma - cosU1 * cosSigma * Math.cos alpha1
      val phi2 =
        Math.atan2 (sinU1 * cosSigma + cosU1 * sinSigma * Math.cos alpha1,
                    (1.0 - f) * Math.sqrt (sq sinAlpha + sq tmp))
      val lambda =
        Math.atan2 (sinSigma * Math.sin alpha1,
                    cosU1 * cosSigma - sinU1 * sinSigma * Math.cos alpha1)
      val cc = f / 16.0 * cosSqAlpha * (4.0 + f * (4.0 - 3.0 * cosSqAlpha))
      val capLL =
        lambda - (1.0 - cc) * f * sinAlpha
                 * (sigma + cc * sinSigma
                            * (cos2SigmaM + cc * cosSigma
                               * (~1.0 + 2.0 * sq cos2SigmaM)))
      val lon2 = wrap180 (lo1 + deg capLL)
      val alpha2 = Math.atan2 (sinAlpha,
                               ~sinU1 * sinSigma + cosU1 * cosSigma * Math.cos alpha1)
    in
      { point = { lat = deg phi2, lon = lon2 },
        finalBearing = norm360 (deg alpha2) }
    end

  (* ---------------- UTM (transverse Mercator, Snyder) ---------------- *)

  val k0  = 0.9996
  val e2  = f * (2.0 - f)        (* first eccentricity squared *)
  val ep2 = e2 / (1.0 - e2)      (* second eccentricity squared *)

  fun zoneOf lon =
    let val z = Real.floor ((lon + 180.0) / 6.0) + 1
    in if z > 60 then 60 else if z < 1 then 1 else z end

  fun centralMeridian zone = real ((zone - 1) * 6 - 180 + 3)

  fun toUtm { lat, lon } =
    let
      (* bring an out-of-range longitude into range first; 180 itself stays
         in zone 60 *)
      val lon = if lon < ~180.0 orelse lon > 180.0 then wrap180 lon else lon
      val zone = zoneOf lon
      val lon0 = centralMeridian zone
      val phi = rad lat
      val lam = rad lon
      val lam0 = rad lon0
      val sinPhi = Math.sin phi
      val cosPhi = Math.cos phi
      val tanPhi = Math.tan phi
      val nu = a / Math.sqrt (1.0 - e2 * sq sinPhi)
      val t = sq tanPhi
      val c = ep2 * sq cosPhi
      val aa = cosPhi * (lam - lam0)
      val m = a * ((1.0 - e2 / 4.0 - 3.0 * e2 * e2 / 64.0
                    - 5.0 * e2 * e2 * e2 / 256.0) * phi
                   - (3.0 * e2 / 8.0 + 3.0 * e2 * e2 / 32.0
                      + 45.0 * e2 * e2 * e2 / 1024.0) * Math.sin (2.0 * phi)
                   + (15.0 * e2 * e2 / 256.0 + 45.0 * e2 * e2 * e2 / 1024.0)
                     * Math.sin (4.0 * phi)
                   - (35.0 * e2 * e2 * e2 / 3072.0) * Math.sin (6.0 * phi))
      val easting =
        k0 * nu * (aa + (1.0 - t + c) * aa * aa * aa / 6.0
                   + (5.0 - 18.0 * t + t * t + 72.0 * c - 58.0 * ep2)
                     * aa * aa * aa * aa * aa / 120.0)
        + 500000.0
      val northing0 =
        k0 * (m + nu * tanPhi
                  * (aa * aa / 2.0
                     + (5.0 - t + 9.0 * c + 4.0 * c * c) * aa * aa * aa * aa / 24.0
                     + (61.0 - 58.0 * t + t * t + 600.0 * c - 330.0 * ep2)
                       * aa * aa * aa * aa * aa * aa / 720.0))
      val (hemi, northing) =
        if lat < 0.0 then (South, northing0 + 10000000.0) else (North, northing0)
    in
      { zone = zone, hemi = hemi, easting = easting, northing = northing }
    end

  fun fromUtm { zone, hemi, easting, northing } =
    let
      val x = easting - 500000.0
      val y = case hemi of South => northing - 10000000.0 | North => northing
      val lon0 = centralMeridian zone
      val e1 = (1.0 - Math.sqrt (1.0 - e2)) / (1.0 + Math.sqrt (1.0 - e2))
      val m = y / k0
      val mu = m / (a * (1.0 - e2 / 4.0 - 3.0 * e2 * e2 / 64.0
                         - 5.0 * e2 * e2 * e2 / 256.0))
      val phi1 =
        mu + (3.0 * e1 / 2.0 - 27.0 * e1 * e1 * e1 / 32.0) * Math.sin (2.0 * mu)
           + (21.0 * e1 * e1 / 16.0 - 55.0 * e1 * e1 * e1 * e1 / 32.0)
             * Math.sin (4.0 * mu)
           + (151.0 * e1 * e1 * e1 / 96.0) * Math.sin (6.0 * mu)
           + (1097.0 * e1 * e1 * e1 * e1 / 512.0) * Math.sin (8.0 * mu)
      val sinPhi1 = Math.sin phi1
      val cosPhi1 = Math.cos phi1
      val tanPhi1 = Math.tan phi1
      val n1 = a / Math.sqrt (1.0 - e2 * sq sinPhi1)
      val t1 = sq tanPhi1
      val c1 = ep2 * sq cosPhi1
      val r1 = a * (1.0 - e2) / Math.pow (1.0 - e2 * sq sinPhi1, 1.5)
      val d = x / (n1 * k0)
      val lat =
        phi1 - (n1 * tanPhi1 / r1)
               * (d * d / 2.0
                  - (5.0 + 3.0 * t1 + 10.0 * c1 - 4.0 * c1 * c1 - 9.0 * ep2)
                    * d * d * d * d / 24.0
                  + (61.0 + 90.0 * t1 + 298.0 * c1 + 45.0 * t1 * t1
                     - 252.0 * ep2 - 3.0 * c1 * c1)
                    * d * d * d * d * d * d / 720.0)
      val lon =
        lon0 + deg ((d - (1.0 + 2.0 * t1 + c1) * d * d * d / 6.0
                     + (5.0 - 2.0 * c1 + 28.0 * t1 - 3.0 * c1 * c1
                        + 8.0 * ep2 + 24.0 * t1 * t1)
                       * d * d * d * d * d / 120.0) / cosPhi1)
    in
      { lat = deg lat, lon = lon }
    end
end
