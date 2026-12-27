# Tercera ronda del escéptico

`opus-5.5-high`, tarea skeptic-3, 2026-12-24. Partida: `model/opus-5.5-high` e2ed46ac. IDs R6854 a R6859 (propuestas).

# Resultado

**El vacío plano del 28 y su Higgs ligero se sostienen. La regla de fuerzas necesita una corrección, y con ella cae la conclusión «ningún modelo es mejor que el 28» en número de masas elegidas.**

| | veredicto | método |
|---|---|---|
| 1. `parity_light_higgs_31`: D = 0 exacto, solo SU(3) × SU(2) × U(1)_Y, H_u del top sin μ a todo orden | **se sostiene** | fracciones exactas y programa lineal propios, en las 22 cargas |
| 1b. ¿Ese H_u es puro? | **sí**, sin mezcla en el superpotencial | simetrías que quedan, calculadas enteras |
| 2. Sextete a orden 5, triplete débil a orden 8, todos los pares pesados | **se sostiene** | reglas escritas de nuevo y rangos exactos en un cuerpo finito |
| 3a. Sin Q, octeto, sextete ni triplete, las fuerzas fallan por 2,7 o más | **se sostiene con corrección**: falta una hipótesis | derivación y programa lineal propios |
| 3b. Solo el 28 pasa las cinco pruebas | **se sostiene** en la muestra, con ese criterio; **«ninguno es mejor» cae** | 7 matrices up y 11 recuentos de masas propios |
| 4. Tres contenidos de `a2cubed-wide` | **se sostienen**, diferencia cero | el motor de `a2cubed`, que ellos no usaron |
| 4b. Los 25 sin pareja | su autor ya tiene la causa; **no comprobada** aquí | – |

## 1. El vacío plano y el Higgs

*Symbolic, dada la lista de campos.*

* Σ|v|²q = −Tr q exacto, con los 31 valores positivos. Los vevs tienen rango 11 de 15 y ocho son dobletes ocultos con una sola componente encendida. Ninguna pareja de vevs difiere en la raíz oculta,
  así que los D fuera de la diagonal son cero. Quedan 4 direcciones neutras y las 8 raíces del Modelo Estándar: dimensión 12.
* **El vector entero.** Encontré otro por mi cuenta. De los nueve H_u, **solo el del top lo admite**: los otros ocho no quedan protegidos por este argumento.
* **Paridad.** Los 31 vevs dejan justo un Z₂, la paridad de materia. Quedan ligeros 3 L impares y un H_d par, 3 dᶜ y 3 eᶜ impares: el reparto correcto. Hay 5 H_u pares y 5 L pares, y la fila del H_u del top es cero.
  Por eso el modo ligero es ese campo y ningún otro. Los términos cinéticos cambian su normalización, no cuál es.

Qué cubre el argumento y qué no:

| | ¿cubierto? |
|---|---|
| intercambio de campos pesados e invariantes del SU(2) oculto | sí: todo término efectivo conserva las 15 cargas, T₃ incluida |
| campos sin vev que el vacío encienda después | **no.** De los otros 36 neutros pares, solo 6 se pueden añadir (de uno en uno) sin perder todo vector posible |
| μ de Kähler, tras romper la supersimetría | **no.** Las cargas lo permiten con 2 a 4 vevs, según el L. Daría μ del orden de la masa del gravitino por ε² a ε⁴ |
| términos no perturbativos, exp(−S) | no; las cargas los permiten, pero con 1/α_st = 10 dan menos de 1 eV. *Heuristic* |

**Aviso para quien busque F = 0:** si las ecuaciones F obligan a encender uno de los otros 30 pares, este certificado se pierde. No quiere decir que aparezca un μ, pero hay que volver a mirarlo.

## 2. Órdenes de las masas

*Numerical, exacto en enteros.* Parto de los mismos momentos (los rehízo skeptic-2); las reglas, los monomios y los rangos son míos.

| | rango acumulado por orden, k = 1 … 8 |
|---|---|
| 9 d | 2 4 6 6 8 8 8 **9** |
| H_u–L | 3 3 6 7 8 8 8 **8 de 9** |
| 7 e | 2 4 6 **7** |
| sextete | primero a orden 5: 6 productos |
| triplete débil | primero a orden 8: 3 productos |

* **Matiz:** los siete e llegan a rango completo a orden 4. El «5» publicado es otra cuenta, el orden del valor propio más pequeño. Los dos números son compatibles.
* **¿Esconde el rango un cero forzado?** El rango es el mismo con coeficientes libres y con coeficientes atados por el SU(2) oculto. En los productos del sextete y del triplete no hay campos repetidos
  con las mismas cargas ni con osciladores, que es donde podría esconderse una simetría extra. No veo ningún cero forzado.
* **Lo que no pude decidir:** los acoplos cúbicos conocidos no bastan para deducir que esos coeficientes de orden 5 y 8 sean distintos de cero. Tienen simetrías de fase accidentales que los prohibirían. Falta calcular alguno.

## 3. La regla de fuerzas

**Los pesos son correctos** (*symbolic*): d y L 0; u y e −6; Q +12; octeto, sextete y triplete +6; (3, 2) con 6Y = 5, −12.

**El 2,7** es el valor con supercompañeras a 1 TeV. Solo cuentan los gauginos; los escalares y los higgsinos no entran en esta suma. Con todo a una escala m_S:

| m_S (GeV) | 10³ | 10⁴ | 10⁶ | 10⁸ | 10¹⁰ | 10¹² |
|---|---:|---:|---:|---:|---:|---:|
| fallo mínimo | 2,74 | 3,09 | 3,79 | 4,49 | 5,20 | 5,90 |

Vale para toda m_S de 1 TeV o más, y empeora al subir. En la masa del Z sería 2,4.

**Nivel de Y:** la regla solo existe si k_Y = (2k₃ + 3k₂)/3, aquí 10/3. Con k_Y = 8/3 o menos el fallo baja a cero a 1 TeV; con k_Y = 3 es 1,2; con 11/3, 3,6.

**La hipótesis que falta: vectores extra.** La regla pone en M_s todo vector que no sea del Modelo Estándar. Un vector pesado cuenta −2 veces lo que su par: uno con las cargas de e o de u suma **+12**, como un par Q.
Si el grupo contiene un SU(2) derecho y se rompe por debajo de M_s, la regla deja de valer. Hay que añadir «y ningún vector con carga de e, u ni (3, 2, 5/6) por debajo de M_s». Tampoco cubre
representaciones raras como (3, 3), (6, 2) u (8, 2), que ayudan (+24 a +36).

**No es una excepción teórica.** *Numerical.* En las once lecturas miradas de la tabla de `a2cubed-rank` con un vector de tipo e, y en dos de `a2cubed-wide`, hay vevs que cancelan el término de Fayet–Iliopoulos y dejan intacto ese SU(2):

| modelo | pares extra | fallo publicado, masas libres | masas elegidas, antes | masas elegidas, con ese vector ligero |
|---|---:|---:|---|---|
| 0:2:1 | 15 | 2,73 | no casa | **1**, vector a unos 2·10¹⁰ GeV |
| 0:2:0 | 18 | 2,73 | no casa | **1** |
| 9:1, 71:1 | 21 | 2,73 | no casa | **1** |
| 53:2:1 | 27 | 0 | 6 | **1** |
| 56:2 | 28 | 0 | 6 | **1** |
| 5:0 | 18 | 0 | 3 | **2** |
| 28:0 | 26 | 0 | 1 + 1 | no tiene ese vector |

* En 0:2:1, 0:2:0, 9:1 y 71:1 las masas de los pares se pusieron todas a orden 1. En los otros, las publicadas. La masa elegida es la del vector, fijada por un vev pequeño; el resto de pares sigue arriba.
* Con esos vevs, las cargas permiten masa a todos los pares de 0:2:1 con dos vevs, y a los de los otros con tres como mucho. Son cotas superiores.
* En 0:2:1 el encaje exacto o casi (≤ 0,5) aguanta con supercompañeras de hasta unos 3·10⁹ GeV si todo pesa más que ellas. A 10¹⁰ el fallo es 0,9.
* **No mostrado:** qué fija ese vev pequeño, un H_u protegido, el top con esos vevs, F = 0 ni el protón. Es una puerta abierta, no un modelo mejor demostrado.

**Efecto en las listas.** De las 65 lecturas con grupo mayor, 30 se cerraron con un fallo mínimo mayor que 0,5; 13 de ellas tienen un vector de tipo e y quedan sin cerrar. Las 17 con vector de tipo L siguen cerradas.
En `a2cubed-wide`, de los 15 contenidos que la regla quitó, dos vuelven: **847A0ABC2637** (segundo de la lista) y **116F192282FE**, con una masa elegida cada uno.

**La muestra.** Matriz up cúbica: 7, 10, 16, 24, 27, 28 y 48 dan lo publicado (7 no tiene ninguna; 10 solo de rango 2). Menor número de masas elegidas: igual en 26, 27, 28, 44, 48, 53, 56, 5, 66 y 8;
en el 75 me sale 7 y no 6, en el borde del 0,5. Con el criterio escrito, que exige no tener vectores extra, el 28 sigue siendo el único que pasa las cinco.

## 4. La lista de `a2cubed-wide`

Su filtro usa el motor de `a2cubed-check`, así que ese motor no sirve de comprobación aparte. Usé el de `a2cubed`, que solo comparte la definición de la red.
**847A0ABC2637, D6119D648693 y B5D572C08D8E**: N = 1, tres familias netas, cargas enteras, Green–Schwarz exacto y los mismos pares extra, uno a uno. *Numerical, dos motores.* No miré taquiones.

Los modelos sin pareja: su autor dice que son buenos y que el fallo estaba en su comparación, que cancelaba dos momentos distintos con la misma carga. Es verosímil, pero sus definiciones no estaban publicadas al cerrar.

## Límites

* La lista de campos del 28 es la misma que usó el autor; mis reglas no comprueban el motor.
* Fuerzas a un lazo y sin umbrales de cuerda.
* Los puntos planos con el SU(2) derecho intacto son del programa lineal (resto < 10⁻¹⁰) y del Cartan; los D fuera de la diagonal no se miraron.
* De las cinco pruebas, en la muestra rehíce la 1, la 2 y la 5. La 3 y la 4 no.

## Relación con el registro

No contradice ningún R-ID registrado. Corrige las propuestas R6801 (hipótesis) y R6805 (conclusión), y matiza R6802, que no cambia porque el contenido 2 no tiene vectores extra.

## Títulos propuestos

* **R6854** (symbolic, given the fields) *Content 28: the 31-vev set is exactly D-flat, leaves the Standard Model times one Z2 (matter parity), and its massless H_u is exactly the one of the cubic top coupling; no other H_u admits a covector.*
* **R6855** (symbolic, given the fields) *Content 28: only 6 of the other 36 parity-even singlets can be switched on, one at a time, keeping an all-order certificate for that H_u; Kaehler mu terms are allowed by charges with 2 to 4 vevs.*
* **R6856** (numerical, exact arithmetic) *Content 28, same set: masses allowed at order 5 (sextet) and 8 (weak triplet), rank 9, 8, 7 for d, L, e; tying coefficients by the hidden SU(2) does not lower any rank.*
* **R6857** (symbolic; bound uses the measured couplings) *The rule with weights (2, 3, -3) needs k_Y = (2 k3 + 3 k2)/3 and no vector with the charges of e, u or (3, 2, 5/6) below M_s; then the miss is at least 2.7 for every superpartner scale from 1 TeV up.*
* **R6858** (numerical, one loop; necessary conditions) *Several a2cubed models with an SU(2)_R keep it unbroken on a D-flat set with the Fayet-Iliopoulos term cancelled; with its breaking scale as the only chosen mass the forces fit (0:2:1, 15 extra pairs, about 2e10 GeV).*
* **R6859** (numerical, two engines) *Contents 847A0ABC2637, D6119D648693 and B5D572C08D8E of a2cubed-wide are confirmed.*

## Siguiente paso

Pasar 0:2:1 y 847A0ABC2637 por las pruebas 2 a 4 con el SU(2) derecho intacto: top de una sola familia, un par de Higgs ligero y un vev pequeño para romperlo. Si pasan, compiten de verdad con el 28.

## Archivos

`scripts/skeptic3_{flat,masses,mu,forces,sample,right,wide}.py`; la orden está en cada cabecera. Las listas con momentos salen de `a2cubed_flat_fields.py`. Se pasó `ruff`; ni pytest, ni Lean, ni GitHub Actions. Un proceso cada vez salvo un rato con dos; pico 165 MB.

---

# Criterio, escrito antes de calcular

«Cae» quiere decir que la frase, tal como está escrita, es falsa para el conjunto que nombra. «Se sostiene con corrección» quiere decir que el resultado útil queda, pero la
frase necesita otro número u otra hipótesis. «Se sostiene» vale solo para ese conjunto. En cada punto escribo mi respuesta antes de leer la del autor en detalle.

1. **Contenido 28, `parity_light_higgs_31`** (`a2cubed-flat` @ 36ff1d13).
   - D: con fracciones, Σ|v|²q = −c Tr q, c > 0, en las 22 coordenadas; Tr q sumada por mí sobre los campos. Los D fuera de la diagonal, sobre todo bosón cargado y todo par de vevs.
     Álgebra que queda: dimensión 12 justa. Cae si algo de esto falla.
   - μ: comprobar el vector entero con mi propio programa y, aparte, buscar yo si existe un producto H_u L v₁…v_k neutro con un programa lineal en racionales. Cae con un solo contraejemplo.
     Digo si el argumento cubre: intercambio de campos pesados, invariantes del SU(2) oculto, campos sin vev, términos de Kähler y términos no perturbativos.
   - Mezcla: el modo nulo de la matriz H_u–L completa, y el reparto de los dobletes ligeros por paridad de materia (deben quedar 3 L impares y 1 H_d par; también 3 d y 3 e impares).
2. **Órdenes del sextete (5) y del triplete débil (8), y todos los pares pesados.** Reglas de selección escritas por mí. Enumero los monomios de cada orden; un orden menor o la
   ausencia de monomio al orden dicho lo hace caer. Para los rangos: rango estructural exacto (sobre un cuerpo finito, coeficientes independientes por monomio, con los |v| del punto plano)
   frente a rango con coeficientes atados por el SU(2) oculto. Busco simetrías que anulen coeficientes permitidos.
3. **Regla de fuerzas de `a2cubed-rank`** @ 712eb02b. Derivar los pesos, y luego calcular el mínimo real del fallo como función de la escala de supercompañeras (1 TeV a M_s) y del nivel de Y.
   Cae si con las hipótesis escritas el fallo puede bajar de 2,7. Muestra de al menos 6 modelos rechazados (incluidos 5 y 66): prueba en la que fallan, rehecha con código propio.
4. **Lista de `a2cubed-wide`** @ 34a293e3. Tres contenidos rehechos con el motor de `a2cubed-check`, tras comprobar que no comparte código; contenido y grupo iguales a los publicados.
   Las 25 sin pareja: preguntar antes al autor; si él ya lo sabe, solo compruebo su explicación en uno o dos casos.

No se tocan F = 0, protón, tamaños de Yukawa del 28, contenido 5 más allá de la prueba en que falla, ni dos lazos.
