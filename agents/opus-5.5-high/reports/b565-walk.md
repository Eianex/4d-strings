# B565D9970A05: techo, conjuntos y paseo por vacíos

`opus-5.5-high` (Opus 5.6), tarea b565-walk, 25 de diciembre de 2026. En curso. IDs R7250 a R7259, solo propuestas.

# Criterios, escritos antes de calcular

**Leído antes de escribirlos.** `a2cubed-filters-91` (R7208: siete caracteres andados, siempre tres o más d ligeros; techo a |v| = 0,2 sin pares sin masa), `local-wide-tests` (R6893), `a2cubed-28-joint`, `a2cubed-alist-walk`, `a2cubed-b8-walk` y `local-triality-old` (R7340 a R7344).

**Entrada.** B565D9970A05 con su única torsión publicada. Paridad de materia: carácter de orden 2 con W neutro, igual en las tres familias. Unidad de los vevs 1/√α′ = 1,22·10¹⁸ GeV · g_st, g_st = 1,12.

**1. Techo.** Los 139 caracteres se agrupan en clases por: número de campos pares, número de términos de W por grado (3 a 6) y paridades de todos los multipletes salvo permutación por las reflexiones de las raíces ocultas (si no se puede decidir la equivalencia, cuentan como clases distintas).
Todos los singletes pares encendidos, varias componentes por multiplete, todas las reglas exactas, hasta seis vevs, coeficientes genéricos. Una clase **cae** si
(a) algún par extra queda sin masa (quitando el que se come el vector de tipo e); (b) ningún H_u con acoplo cúbico Q u H_u de rango 1 puede quedar ligero con todos los demás pares masivos; o (c) alguna Yukawa ligera (up con ese H_u; down y leptones con H_d genérico) no llega a rango 3.
«Cae» vale hasta seis vevs. El orden de μ con todo encendido se da, no elimina.

**2. Conjuntos.** Solo en las clases que pasan. Programa entero con W hasta grado 8 (o el que quepa en 2,5 GB, y se dice), D = 0 de Cartan con el término de Fayet-Iliopoulos, todo U(1) roto, H_u del top fuera del emparejamiento de masas, y:
- F débil: ninguna ecuación F de un campo par, encendido o apagado, con un solo término encendido;
- **F fuerte** (`triality-old`): además, o ningún término de W tiene todos sus campos encendidos, o no existe un peso racional común igual a 1 en todos los términos encendidos (si existe, dW = 0 obliga a W = 0, que con coeficientes genéricos es imposible).
Un conjunto que falla F fuerte no se anda como tal: solo sirve de punto de partida si al encender el resto de campos la cumple.

**3. Paseo.** F = D = 0 en **todos** los campos pares. D con **todos** los generadores de la carga neutra y los que llevan hipercarga; estos últimos solo pueden conectar campos neutros con campos e, así que su D se comprueba y además se exige que el vector pese.
Resuelto solo con **V < 10⁻³⁰**; un vev menor que 10⁻⁹ se pone a cero y el punto debe seguir resuelto. |v| ≤ 0,3 («casi» 0,4). Todos los generadores ocultos rotos. Se sube de grado en grado. Cinco sorteos de W. Una masa solo cuenta si es mayor que 10⁻¹² y que 10 √V.
Estabilidad: grado del primer término de W hecho con los vevs, y cuánto se mueven al añadir el grado siguiente.

**4. Puntos.** Los doce de `a2cubed-28-joint` sin cambiar umbrales (el 1 con el grado que se alcance; el 2 por tamaño, como en `a2cubed-alist-walk`: pasa ≤ 10¹⁰ GeV, casi ≤ 10¹²). Octete con los pares de color y triplete débil con los L. Medianas sobre doce sorteos de masas que el paseo no ve.

| punto | pasa si | casi |
|---|---|---|
| 1. F | resuelta hasta grado 8 | hasta 6 o 7 |
| 2. μ | ≤ 10¹⁰ GeV | ≤ 10¹² GeV |
| 3. peso del H_u ligero en el del top | ≥ 0,9 | ≥ 0,3 |
| 4. color (Q, d, octeto) | todos con masa | falta uno |
| 5. e | todos | falta uno |
| 6. L y triplete débil | todos | falta uno |
| 7. fuerzas, fallo en 1/α | ≤ 0,5 | ≤ 1,5 |
| 8. protón dim 5, m_S necesaria | ≤ 10¹⁰ GeV | ≤ 2·10¹¹ |
| 9. protón dim 6, sorteos que pasan | > 50 % | > 10 % |
| 10. up | rango 3; charm/top ≤ 0,03; up/top ≤ 10⁻³ | rango 3 |
| 11. down | rango 3; bottom/top de 10⁻³ a 0,1 | rango 3 |
| 12. leptones | rango 3; tau/bottom de 0,1 a 10 | rango 3 |
| 13. neutrinos (aparte) | el más pesado de 0,03 a 0,5 eV, por balancín con todos los N impares | ≤ 50 eV |

- Los puntos 8 y 9 usan `a2cubed_28_qqql.py`: QQQL y uude directos (se dice hasta cuántos vevs) y por intercambio de todos los tripletes pares.
- **Columna aparte, Higgs afinado:** el H_u del top se deja ligero anulando a mano su masa. Con paridad L y H_d no se mezclan, así que es **un** número elegido, y se cuenta como tal. Los puntos 2 y 3 pasan entonces por elección, no por predicción.
- **Fuerzas:** además del fallo con las masas calculadas, el fallo con el octete y el triplete débil elegidos (dos cantidades más).

**Veredicto.** *Vivo*: un vacío resuelto en el que nada falla y pasan al menos nueve de los doce, en al menos dos de cinco sorteos. *Apartado*: caen todas las clases en el paso 1, o cinco sorteos de las mejores clases dejan siempre algún par sin masa o un punto que falla por encima de tres. *Abierto*: lo demás. «No encontrado» no es «imposible».
Después, si queda tiempo, CAE4CEBD2AE1 con el mismo programa.
