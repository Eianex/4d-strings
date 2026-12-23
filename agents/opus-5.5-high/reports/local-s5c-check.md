# Comprobación independiente de S5c: los números son correctos, pero el descarte por las fuerzas no es firme

Tarea `s5c-check`, opus-5.5-high (Opus 5.6), 23–24 de diciembre de 2026. Revisa `s5c-decision.md` de la rama `opus-5.5-high/s5c-decision` (0ba7ce0c), secciones 3 y 5.

«Vev» es el valor de un campo en el vacío. «Orden n» es el número de campos (en W) o de vevs (en una masa). W es el superpotencial. «Par» es un D–dᶜ o un H_u–L. m_S es la masa común de las superpartículas y los sobrantes.

## 1. Resultado

| afirmación | original | aquí | |
|---|---:|---:|---|
| fermiones de Weyl de S5c (pedido en #605) | 324 | 324 | coincide campo a campo |
| S5 y S5b | 300 y 304 | 300 y 304 | coincide |
| términos mínimos de W | 414 | 414 | la misma lista |
| conjuntos máximos sin W | 364 | 364 | los 364 con certificado exacto |
| de ellos, con todos los pares pesados | 0 | 0 | con certificado exacto |
| conjuntos que sirven hasta orden 16 | 384 | 384 | la misma lista, y todos los pasos intermedios |
| fallo de 1/α₁ con A = 25 | −2,9 a −2,2 | −3,04 a −2,28 | diferencia máxima 0,12 (margen 0,3) |

**El criterio de aceptación se cumple. No he encontrado ninguna regla equivocada que cambie un número.** Sí hay tres precisiones, y la segunda y la tercera debilitan la lectura del informe original:

1. **La regla de cargas R es la correcta, y es decisiva.** La versión antigua, sin las fases γ, prohibiría los 414 términos.
2. **El «imposible a todos los órdenes» depende de los términos de orden 18 y 20.** Nadie ha calculado sus coeficientes. Si fueran cero, 117 conjuntos tendrían W = 0 y todos los pares pesados.
3. **El fallo de las fuerzas supera el límite de 2 por poco, y ese margen no está calculado.** Si los tripletes pesan m_S/3 y el par (3,2) pesa 3 m_S, el fallo baja a entre 1,3 y 2,0. El número es correcto; el descarte no es sólido.

Además, el original dice que los 384 «necesitan una condición sobre z». Con coeficientes genéricos, **48 piden una, 192 piden dos y 144 piden tres**. El que resolvieron es de los de una.

## Criterio de aceptación (escrito antes de calcular)

1. **Espectro.** Reconstruir S5c desde la red con código nuevo y comparar campo a campo (cargas, sector, momento H, momento derecho) con los datos del repositorio. Recuento de fermiones de Weyl pedido en #605: 324 (S5: 300; S5b: 304).
2. **Enteros.** Coincidencia exacta de 414 / 364 / 0 / 384, o un contraejemplo explícito, o una regla equivocada con nombre y su consecuencia.
3. **Fuerzas.** El fallo de 1/α₁ (de 2,2 a 2,9) reproducido con margen de 0,3.
4. Separar lo que depende de una regla solo heurística, y decir cómo cambia la conclusión sin ella.

Dos métodos para cada recuento. Los acoplos de orden 5 no se recalculan aquí.

## 2. Espectro

**Método.** El modelo es una red par autodual de signatura (22,6) con un giro de orden 6. Escrito de forma adecuada, el giro es una reflexión de 8 direcciones izquierdas más un desplazamiento. Entonces los estados se cuentan sin funciones theta: en los sectores impares, el emparejamiento de niveles fija la proyección. El código no importa nada del repositorio.

* Toma como dato la definición del modelo: la base de la red, la reflexión y el desplazamiento de la órbita 5, exportados con las funciones del repositorio, y el vector δ de S5c. No he vuelto a deducir ese cambio de descripción.
* Da 420 para la órbita 5, que es el valor conocido.
* En S5c, los 288 campos quirales coinciden con la tabla guardada en sector, 14 cargas, momento H y momento derecho: cero diferencias. Con 36 gauginos, 324.
* La otra torsión de cada caso da 276, 296 y 300: son otros modelos.
* En el lugar del toro con el Higgs ligero salen 220 campos quirales y 28 gauginos, como en la tabla. Ahí he comparado el número total, no campo a campo.
* Las cargas dan k_Y/k₂ = 5/3 y los coeficientes b = (18,6; 15; 12) con todo sin masa: exactamente los que usa el cálculo de fuerzas.

*Numerical, dos métodos: este y los del repositorio.*

## 3. Reglas de selección

**Deducción propia.** El momento derecho p se conserva. Cada cambio de imagen (el operador que cuenta los campos de más) añade una raíz fija:

* plano 2: una de tres raíces de A2, y su número es n₂ = −1 − Σr₂;
* plano 1: una de cinco raíces de D4, y su número es n₁ = −1 − Σr₁;
* plano 3 y sus módulos: raíces de altura 3, sin límite de número.

| regla | qué pasa si se cambia |
|---|---|
| cargas, sector y momento derecho | exactas. Contienen la regla de los puntos fijos: hay un solo estado fundamental por carga (degeneración 1) |
| **alcance finito de p** con n₁ y n₂ cambios de imagen | falta en el código original, que solo mira clases y alturas. Es una omisión real, pero **no cambia ningún número**: 414, 364, 0, 384 y los pasos intermedios salen igual con y sin ella |
| etiqueta b (orden 2) | no la uso y sale lo mismo: en estos recuentos es redundante |
| sin θ, un término pide θ² (o θ⁴) y θ³ a la vez | es la única con argumento heurístico (los subsectores con N = 2 solo tienen acoplos cúbicos). **Sin ella: 414, 364, 0 y 384, idénticos** |
| cargas R con solo r, sin fases γ | prohibiría los 414 términos y el teorema desaparecería |

**Con la literatura.** [1301.2322](https://arxiv.org/abs/1301.2322) y [1308.3435](https://arxiv.org/abs/1308.3435) muestran que en Z6-II las cargas R llevan una fase γ que antes faltaba, y que su suma es −1 módulo (6, 3, 2). Aquí ese papel lo hace la altura de p: R3 = altura(A2) − r₂ y R6 = altura(D4) − r₁ − 3r₃. Es la misma estructura; la correspondencia no está demostrada término a término, porque esos trabajos tratan orbifolds simétricos. Los tres términos de orden 4 con coeficiente distinto de cero en el punto racional ya contradicen la regla antigua. Las reglas 4 y 5 de [1107.2137](https://arxiv.org/abs/1107.2137) son del tipo del alcance finito.

**Simetría espejo.** He comprobado que es una permutación de los 206 campos, de orden 2, compatible con cargas, sector, r y p. No he vuelto a deducir sus signos. **No hace falta para los recuentos:** ningún término contado se refleja en sí mismo, así que no puede anular ninguno. De los 24 campos deja fijos 15.

## 4. Imposible a todos los órdenes

* **Paridades.** Seis Z2 dejan solo la hipercarga, con 40, 27, 27, 27, 24 y 24 campos. Solo las dos de 24 tienen par el 3·3̄ oculto. Coincide. No hay ninguna que cambie el signo de W.
* **Los 414 términos** cumplen las reglas en aritmética entera: 9 de orden 4, 18 de orden 5, 342 de orden 18 y 45 de orden 20.
* **Los 364 conjuntos**, segundo método: 336 se excluyen con una desigualdad racional exacta, 19 porque la red de enteros no alcanza las cargas de W, y 9 con las dos cosas. No queda ninguno que dependa del programa entero.
* **Reparto:** 177 sin D = 0, 79 con un U(1) de más y 108 con solo la hipercarga, igual que el original.
* **Pares:** en los 108 nunca pesan los 3 + 4 pares D–dᶜ a la vez; lo máximo es 6 de 7. Para los ceros que no pude certificar (81 de 4521) supuse que sí había masa, y aun así no sale.

**De qué depende**

* **De que los términos de orden 18 y 20 no sean cero.** Son 387 de los 414. Sin ellos hay 508 conjuntos máximos, y en 117 pesan todos los pares con solo la hipercarga. Quitando solo los de orden 20 quedan 54; solo los de 18, 45.
* El tamaño de esos términos es ínfimo (el original da W entre 10⁻²¹ y 2·10⁻¹³). En la práctica, lo que separa «imposible» de «posible» es ese W diminuto.
* **De que los coeficientes sean genéricos.** Los de orden 4 no son independientes: tienen el mismo módulo en grupos. He comprobado con los valores guardados que eso no abre la puerta: con los nueve términos de orden 4 encendidos no hay solución de F = 0, incluidas las ecuaciones de los módulos z (el valor singular que debería anularse vale 0,23 del mayor). *Numerical, solo para el conjunto completo de los nueve.*
* De las hipótesis del original: solo campos neutros con vev, paridad Z2, 3·3̄ par.

## 5. Los 384

| paso | original | aquí |
|---|---:|---:|
| sin W hasta orden 12 | 8 535 840 | 8 535 840 |
| top a orden 2 | 2 820 011 | 2 820 011 |
| D–dᶜ pares; todos | 270 643; 22 998 | 270 643; 22 998 |
| H_u–L pares; todos | 22 998; 22 998 | 22 998; 22 998 |
| dos familias down y de leptones | 12 918 | 12 918 |
| D = 0, solo hipercarga, F sin términos sueltos | 544 | 544 |
| sin condición ℓ·z = 0 | 384 | 384 |

Mis rangos se calculan módulo un primo, no con números reales. El primer W es de orden 18 en los 384; 216 tienen rango (2, 2) y 168 rango (3, 3).

**Que haya solución de F = 0 no está mostrado para los 384.** El filtro solo quita las ecuaciones con un único término. En todos quedan seis ecuaciones, y los vevs no bastan para resolverlas: faltan una, dos o tres condiciones sobre los coeficientes. Los cuatro módulos z pueden darlas si los acoplos de orden 5 dependen de z como hace falta. Eso lo decide el cálculo de la otra sesión. Las relaciones entre esos seis acoplos pueden cambiar estos números de condiciones.

## 6. Las fuerzas

Código nuevo a dos lazos, con el top. **Tomado del repositorio sin recalcular:** los umbrales de la cuerda, la fórmula del condensado con sus umbrales, y las masas de los pares de los 17 sorteos con acoplos al azar.

| con m_S = m₃/₂ | fallo en 1/α₁, aquí | original | fallo en 1/α₃, aquí |
|---|---|---|---|
| punto racional | −3,39 a −2,63 | −3,3 a −2,5 | −1,0 a +0,3 |
| A = 22,6 | −3,08 a −2,32 | −3,0 a −2,2 | 0,0 a +1,4 |
| A = 25 | −3,04 a −2,28 | −2,9 a −2,2 | +0,2 a +1,5 |
| A = 29,5 | −2,98 a −2,22 | −2,9 a −2,1 | +0,5 a +1,8 |

La diferencia, siempre de 0,12 o menos, puede venir de los datos de partida y del Yukawa del top; no la he desglosado.

**Cuánto se mueve el fallo** (A = 25):

| cambio | fallo en 1/α₁ |
|---|---|
| tripletes débiles a m_S/3 | −2,50 a −1,74 |
| par (3,2) a 3 m_S | −2,57 a −1,81 |
| las dos cosas | **−2,02 a −1,27** |
| las dos al revés | −4,06 a −3,30 |
| todos los pares a 1,2·10¹⁸ g_st GeV, un caso | −1,32 |

* Factores de 3 entre masas que solo se conocen por su orden de magnitud mueven el fallo una unidad en cualquier sentido.
* Un D–dᶜ muy ligero empeora el fallo; un H_u–L muy ligero lo mejora. Esas masas salen de acoplos al azar.
* Con las dos cosas, 1/α₃ falla entre +0,8 y +2,1: no es un ajuste bueno, solo impide llamar «descartado» a un fallo de 2,2.

## 7. Estado de cada afirmación

| afirmación | estado |
|---|---|
| 324, 300 y 304 fermiones | numerical, dos métodos |
| 414 y 364, con las reglas de la sección 3 | symbolic (certificados enteros) |
| ningún vacío con todos los pares a todo orden | symbolic para las reglas; **heuristic** en que los 387 coeficientes de orden 18 y 20 no se anulan |
| 384 conjuntos | symbolic, con rangos genéricos |
| existe solución de F en ellos | conjecture |
| fallo de 2,3 a 3,0 | numerical, con umbrales y masas del repositorio |
| S5c descartado por las fuerzas | heuristic; no firme |

No contradice ningún R-ID. **Límites:** no he revisado umbrales, condensado, los 96 conjuntos con un par ligero ni la solución numérica con 15 vevs. D = 0 se decide con un programa lineal en coma flotante.

## 8. Títulos propuestos (solo propuestas)

* **R6300** *S5, S5b, S5c: 300, 304 and 324 Weyl fermions from an elementary Hamiltonian count (reflection of 8 left directions plus a shift); the 288 chiral fields of S5c agree one by one with the stored table* (numerical)
* **R6301** *S5c: exact right-moving momentum with a finite number of picture changes is stronger than the class and height rules, but changes none of 414, 364, 0, 384; the gamma-phase (height) part of the R charges is essential* (symbolic)
* **R6302** *S5c: exact integer certificates that the 364 maximal subsets of the 24 even fields have no term of W and never make all seven D-d^c pairs heavy* (symbolic)
* **R6303** *S5c: the all-order no-go rests on the 387 terms of order 18 and 20; without them 117 maximal subsets have W = 0, all pairs heavy and only hypercharge* (symbolic)
* **R6304** *S5c: of the 384 supports, 48, 192 and 144 need one, two and three conditions on the couplings for F = 0* (symbolic, generic coefficients)
* **R6305** *S5c with m_S = m_3/2: miss of 1/alpha_1 between -3.0 and -2.3 at A = 25 with a second code; factors of 3 in the triplet and (3,2) masses bring it to -2.0 to -1.3* (numerical)

## 9. Siguiente paso

Con los seis acoplos de orden 5 en la mano, empezar por los 48 conjuntos que piden una sola condición. Antes de aplicar el límite de 2 unidades hay que calcular el reparto de masas de tripletes, octetes y par (3,2) alrededor de m₃/₂: hoy decide el resultado y nadie lo ha calculado.

## 10. Reproducir

```bash
export PYTHONUTF8=1 OPENBLAS_NUM_THREADS=1
S=agents/opus-5.5-high/scripts
git show origin/opus-5.5-high/s5c-decision:agents/opus-5.5-high/data/e6_s5c_decision.json > local/dec.json
git show origin/opus-5.5-high/s5c-decision:agents/opus-5.5-high/data/e6_v18_forces.json > local/v18.json
python $S/s5c_check_spectrum.py            # 10 s
python $S/s5c_check_exact.py --save        # 4 min
python $S/s5c_check_certify.py             # 35 s
python $S/s5c_check_pairs.py --save        # 5 min
python $S/s5c_check_census.py --save       # 45 s; con no-n2, sin la regla de los subsectores
python $S/s5c_check_sensitivity.py local/dec.json
python $S/s5c_check_forces.py local/dec.json local/v18.json --save
```

Comprobado: `ruff check` en los ocho scripts y una ejecución de cada uno. No hay test nuevo ni he ejecutado pytest.
