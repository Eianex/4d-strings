# Energía del vacío a un lazo del modelo 610

## Resultado

1. **En el punto racional V = −0,0322564 M_s⁴** (I = 100,5462). Es negativa. *numerical*
2. **El dilatón no tiene mínimo.** En el marco de Einstein V_E = −0,0020160 g⁴ M_P⁴, con g² = k_a g_a². V_E baja al crecer g: empuja hacia acoplamiento fuerte. *symbolic para la potencia, numerical para el número*
3. **El punto racional no es un extremo de V: es un punto aislado.** De las 16 direcciones neutras del toro ninguna es segura. Cualquier movimiento, por pequeño que sea, vuelve taquiónico un escalar que allí no tiene masa, a primer orden. La integral de un lazo diverge en cuanto se sale del punto. No existen ahí gradiente ni curvatura de V. *numerical*
4. **Hay otra región sin taquiones, separada del punto racional.** Contiene puntos que conservan todo el grupo gauge del modelo 610 y tiene estados con masa² estrictamente positiva donde antes estaba el problema. En ella V cambia de signo. Los descensos de V que he seguido acaban todos en el borde donde aparece un taquión; no he encontrado un mínimo. *numerical, búsqueda no completa*

El punto 3 coincide con lo que comunicó el agente de masas (rama `opus-5.5-high/yukawa-610`). Lo obtuve por separado, sin usar su código.

## 1. Normalización y control de la integral

V = −(M⁴/2) I, I = ∫_F d²τ/τ₂² Z, M = M_s/2π, M_s = 1/√α′. Son las ecuaciones (2.1), (2.2) y (2.8) de [arXiv:1502.03087](https://arxiv.org/abs/1502.03087).

| control | resultado |
|---|---|
| cuerda SO(16) × SO(16) en D = 10 con la misma convención | I = −725,967; el artículo da Λ = −I ≈ 725 |
| el mismo orbifold sin h (supersimétrico) | \|Z\| = 3 · 10⁻¹² en un τ genérico |
| invariancia modular de Z (T y S) | 2 · 10⁻¹¹ |
| N_b − N_f a partir de Z | 351,9998 |
| N_b − N_f contando estados | 1152 − 800 = 352 |
| multiplicidad de estados con masa² < 0 | 0 en los tres niveles posibles |

La cuenta de estados es: 4 de la gravedad (gravitón 2, dilatón 1, axión de B 1), 64 de 32 bosones gauge, 1084 escalares y 400 fermiones de Weyl.

**Cola.** El borrador ajustaba una exponencial con dos puntos. Ahora se proyecta primero sobre el modo constante en τ₁, se extraen las multiplicidades n_j de los niveles α′m² = 4j/6 y se integra cada uno exactamente con E₃. Las primeras: 352, −1151,91, 12513,8. Solo la primera debe ser entera con esta precisión.

| nodos | corte τ₂ | I | cola |
|---|---:|---:|---:|
| 6 × 9 | 2,0 | 100,546189 | 43,42 |
| 8 × 12 | 2,0 | 100,546170 | 43,42 |
| 8 × 12 | 2,5 | 100,546170 | 28,04 |
| 10 × 15 | 3,0 | 100,546171 | 19,53 |

Error de la integral: 2 · 10⁻⁶ al variar corte y nodos. El commit `d965ba8` de la línea `dot` usa el mismo tipo de cola (multiplicidades y E₃) en otro modelo; solo he comparado el método.

El borrador tenía además un redondeo a 9 cifras en las clases de pegado y un corte corto en las thetas. Están corregidos. El valor redondeado del borrador, 100,5, no cambia.

## 2. Dilatón

En el marco de la cuerda V no depende del dilatón a un lazo. Al pasar al de Einstein se multiplica por (M_P² / término de Einstein de la cuerda)².

Con m² = 4h/α′, k_a g_a² = g² = 4κ²/α′, es decir M_s = g M_P/2 con M_P reducida. Lo he deducido comparando el intercambio de los vectores de Kaluza–Klein y de B en un círculo. Entonces

V_E = (V/M_s⁴) g⁴ M_P⁴/16.

Aviso: Dienes ([hep-th/9602045](https://arxiv.org/abs/hep-th/9602045), ec. 2.6) escribe 8πG/α′ = g², que difiere en un factor 4 en α′. Con esa lectura el número cambiaría en 16; la potencia g⁴ y el signo no. El mismo argumento en D = 10 da el exponente 5/2 de la ec. (1.2) de [arXiv:1811.11448](https://arxiv.org/abs/1811.11448).

El dilatón canónico σ cumple g⁴ ∝ exp(2√2 σ/M_P), así que |V_E′/V_E| = 2√2/M_P. Mientras V ≠ 0 no hay solución estática a este orden. Donde V > 0, el empuje es hacia acoplamiento débil.

## 3. Módulos

**Cuáles son.** θ actúa como −1 sobre 8 direcciones izquierdas y 2 derechas (plano 3). No hay otro par izquierda-derecha con el mismo valor propio. Los módulos neutros bajo las 14 cargas de Cartan son 16 reales, el espacio SO(8,2)/(SO(8) × SO(2)), y no solo los 4 del tamaño y la forma de un toro (2,2). El espectro da el mismo número: 8 escalares complejos sin carga. Ninguno mueve δ. La red que se deforma es exactamente 2·(E8 ⊕ A2(−1)), de determinante 3072.

| se conserva | módulos reales |
|---|---:|
| solo el Cartan | 16 |
| SU(3)_c × SU(2)_w | 10 |
| todo el grupo gauge | 6 |

Los demás rompen grupos de nivel 2 a su Cartan.

**Por qué ninguna dirección es segura.** Hay 264 vectores de escalares sin masa en los sectores h y θ²h que dejarían de serlo. Con x e y sus momentos en las 8 + 2 direcciones, un movimiento k cambia α′m²/4 en x·k·y a primer orden. La suma de los x⊗y con pesos positivos es cero (5 · 10⁻¹⁶) y su rango es 16. Si todos los cambios fuesen ≥ 0, su suma nula obligaría a que todos fuesen 0, y el rango a k = 0. Por tanto todo k ≠ 0 tiene al menos un taquión. En 20000 direcciones al azar la masa² baja como α′m² = −c·|k|, con c entre 0,97 y 3,51. Los multiplicadores vienen de la función de partición ya proyectada, así que son estados físicos.

En los desplazamientos 607 y 42 un cálculo previo, con vectores antes de proyectar, da también suma cero y rango 16. Para 607 basta con órbitas libres de θ, que sobreviven siempre; para 42 falta comprobar la proyección.

**Fuera del punto.** Z se escribe como Σ_c F_c(τ) Θ_{N+c}(τ; punto), con 3072 clases. F_c no depende de los módulos y se calcula una vez con la representación de Weil. La parte de Z con potencias impares de θ es nula, así que toda la energía viene del plano 3. Las derivadas son exactas y coinciden con diferencias finitas (−30,1352 y −30,1353; segunda, −16,71 y −16,72).

| punto | I | V/M_s⁴ | \|dV\|/M_s⁴ | N_b − N_f | escalar vigilado más ligero, α′m² |
|---|---:|---:|---:|---:|---:|
| racional | 100,546 | −0,032256 | no definido | 352 | 0 |
| todo el grupo, A | −0,696 | +0,000223 | 0,0033 | 88 | > 0,8 |
| todo el grupo, B | 5,011 | −0,001608 | 0,0112 | 88 | > 0,8 |
| todo el grupo, final del descenso desde B | 21,403 | −0,006866 | 0,0397 | 88 | 0,0006 |
| solo SM, C | −73,486 | +0,023575 | 0,0570 | 72 | 0,019 |
| solo SM, D | 1,809 | −0,000581 | 0,0044 | 76 | > 0,8 |

dV es respecto al parámetro de empuje k; el campo canónico es M_P k. Dos integraciones independientes difieren menos de 10⁻³ en I, y una tercera con corte más bajo, 0,004.

**Descenso de V.** Desde 19 puntos de partida al azar (7 que conservan todo el grupo y 12 que conservan el SM) V baja siempre hasta el borde con α′m² → 0. Al aligerarse un escalar, V baja más. Una búsqueda de puntos estacionarios con el método de Newton no dio ningún mínimo. En muchos casos se aleja hacia empujes grandes, donde I se aplana en 0,02–0,06. En dos casos acaba en sillas casi planas, que no he verificado con más precisión.

## 4. ¿V > 0 o N_b = N_f?

V > 0 sí: puntos A y C. Como la región contiene los dos signos, si A y B están conectados hay puntos con V = 0; no he comprobado la conexión. No he encontrado N_b = N_f: en los puntos mirados vale 72, 76 u 88. V > 0 con N_b > N_f muestra que el signo no lo fija el espectro sin masa.

## Qué se supone y qué falta

* Teoría de perturbaciones a un lazo. No se usan los términos de árbol de los escalares cargados; los estudia otra rama.
* Los módulos no tienen carga bajo el Cartan, luego el índice quiral no debería cambiar (argumento estándar). **No he recalculado el espectro completo en la región nueva**: que siga habiendo tres familias allí es *heuristic*.
* Que la región sea única, conexa o acotada no está estudiado. La búsqueda es local con inicios al azar.
* No está demostrado que no haya un mínimo de V: solo que los 19 descensos no lo encuentran.

## Entrada propuesta para el registro

*One-loop vacuum energy of the non-supersymmetric model 610: V = -0.032256 M_s^4 at the rational point, which is isolated (every one of its 16 torus moduli gives a first-order tachyon), and a separate tachyon-free region where V takes both signs.* Estado: `numerical`.

## Siguiente paso

Calcular con el motor exacto el espectro del modelo en el punto A (todo el grupo gauge, sin taquiones, V > 0): familias, hipercarga y Yukawas. Es mejor punto de partida que el racional.

## Reproducir

`e6_vacuum_energy.py [ÍNDICE] --cache DIR` y `e6_vacuum_moduli.py --cache DIR`, en `agents/opus-5.5-high/scripts/`. Puntos en `data/e6_vacuum_moduli.json`. Con `--search 15` se repiten 7 de los descensos. Los otros 12, el Newton, las diferencias finitas, las direcciones al azar y los casos 607 y 42 se hicieron con guiones auxiliares que no se guardan.
