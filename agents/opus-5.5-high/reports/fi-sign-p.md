# El signo del término de Fayet-Iliopoulos en P y sus parientes

Tarea `fi-sign-p`, opus-5.5-high, 23 de diciembre de 2026. Estado de este archivo: punto 1 cerrado; puntos 2 y 3 en redacción.

## 1. Resultado del signo y el tamaño

**El signo es el estándar, el que ya usaba `valley-p.md`, y no el opuesto.** Un escalar de carga q_A recibe

m²_A = + g² M_s²/(48π²) · q_A·T,  T = Tr q sobre los fermiones levógiros sin masa en 4D (M_s² = 1/α').

Un escalar cuya carga tiene el signo de la traza gana masa positiva; el de carga opuesta la gana negativa y es el que condensa. La lectura estándar de P queda por tanto excluida cerca del origen.

| Comprobación | Resultado | Estado |
|---|---|---|
| Atick-Dixon-Sen (SLAC-PUB-4235, ec. 3.66) y Sen (SLAC-PUB-4344, ec. 18), abiertos | m² = g h Σ q c con c = (g/192π²) Σ n q h: mismo signo y mismo tamaño | literatura |
| Bucle de campo con ∫_F d²τ/τ₂² = π/3 | g² M_s²/(48π²) q_A·T, positivo | heurístico |
| Consistencia de Green-Schwarz: integrar una pareja con masa λφ | ξ = + g² M_s² Tr Q/(192π²) | simbólico, a mano |
| Traza de carga en el nivel izquierdo 1 de 9 modelos supersimétricos | 0 exacto, con sectores sueltos de hasta 316: la integral de cuerda es la traza sin masa por π/3 | numérico |
| 12 Σ q_a q_b q_c = T_a g_bc + permutaciones, 14 padres × 36 desplazamientos | se cumple con coeficiente positivo, error 1e-12 | numérico |

**Dos extremos del segmento.** El término es la suma de dos trozos locales, T = T_0 + T_1, uno en cada extremo. Un escalar de cualquiera de los dos extremos ve la suma: el modo cero de D distingue los extremos, pero el intercambio de los modos masivos restituye T. Lo comprueba el cuártico a nivel árbol entre extremos opuestos, con el código corregido: a m_{3/2} = 0,158 M_s vale q_A·q_B con error menor que 0,001 en las seis parejas calculadas (0,7497 por 0,75; −0,7503 por −0,75).

**Prueba débil, dicha como tal.** De 503 modelos supersimétricos con T ≠ 0, 489 tienen una dirección D-plana con el signo correcto; 14 no la tienen con los campos del toro genérico, y no se ha mirado si aparece en puntos especiales. Con el signo contrario siempre la hay, trivialmente, así que esta cuenta no decide el signo. Lo deciden las otras cinco filas.

**No abierto.** Los artículos de Dine-Seiberg-Witten y Dine-Ichinose-Seiberg no se pudieron descargar; solo se leyó el resumen del primero.
