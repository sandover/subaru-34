SELECT visit, ccd, frame_id, utcobs, band, exptime, seeing, maglimit,
       llcra, llcdec, ulcra, ulcdec, urcra, urcdec, lrcra, lrcdec
FROM pdr3_dud.frame
WHERE visit IN (
    6426, 6428, 6436, 6444,
    7184, 7186, 7194, 7202, 7252, 7254, 7262, 7270,
    9644, 9646, 9654, 9662, 9670, 9678, 9808, 9810, 9818, 9826
)
ORDER BY visit, ccd
