# Look for an independent season

Start with the five July 2025 Rubin r exposures. The nominal motion spans 86″ in five days. The synthetic test used r ≈ 23.9. Check local depth and chip coverage before interpreting a blank. Keep November separate until July passes the [frozen procedure](rubin/README.md).

| UTC | Visit | Filter | RA (°) | Dec (°) | Major axis (″, 1σ) |
|---|---|---|---:|---:|---:|
| 2025-07-19T06:45:31.806 | 2025071800387 | r | 6.5234644 | 4.2786432 | 1.53 |
| 2025-07-20T06:43:05.173 | 2025071900531 | r | 6.5197489 | 4.2772931 | 1.53 |
| 2025-07-22T08:06:04.071 | 2025072100580 | r | 6.5109057 | 4.2739988 | 1.53 |
| 2025-07-23T08:07:16.888 | 2025072200530 | r | 6.5060482 | 4.2721477 | 1.53 |
| 2025-07-24T07:11:29.580 | 2025072300432 | r | 6.5010503 | 4.2702174 | 1.53 |
| 2025-11-09T02:36:40.194 | 2025110800153 | g | 4.8110444 | 3.5174189 | 1.44 |
| 2025-11-09T02:37:18.074 | 2025110800154 | g | 4.8110383 | 3.5174160 | 1.44 |
| 2025-11-09T02:40:36.241 | 2025110800159 | g | 4.8110064 | 3.5174008 | 1.44 |
| 2025-11-09T02:41:14.095 | 2025110800160 | g | 4.8110004 | 3.5173979 | 1.44 |

The [full forecasts](rubin/predictions.json) include the two-dimensional covariance and alternative fits. The 21-position solution assumes the archive matches. A fit using only Subaru and CFHT puts July about 49″ away. Use the full ellipse in the procedure. Split July into groups of two and three, check both against nearby sky, and measure sensitivity with hidden artificial sources. A repeat in November would test the link across seasons.
