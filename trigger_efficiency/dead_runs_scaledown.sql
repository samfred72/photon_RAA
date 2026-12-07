-- Photon 12 GeV (GL1 bit 23) scaledown for the 37 runs where it never fired.
-- scaledown >= 0: bit enabled (0 = every trigger accepted); -1: disabled.
SELECT runnumber, scaledown23, scaledown14 AS mb_scaledown
FROM gl1_scaledown
WHERE runnumber IN (68352, 68353, 68354, 68355, 68362, 68376, 68382, 68386, 68388, 68389,
                    68715, 68730, 68731, 68732, 68742, 68743, 68744, 68745, 68746, 68748, 68749, 68750,
                    68883, 68884, 68885, 68886, 68887, 68889, 68890, 68893, 68899, 68900, 68903, 68904,
                    68905, 68906, 68907)
  AND scaledown23 >= 0
ORDER BY runnumber;
