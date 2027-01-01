# build-twinlaw: ¿qué obliga la ley de los gemelos en los acoplos y en la masa del Higgs?

*Entrega en curso. La parte A está escrita y subida antes de contar nada en otras clases.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18568 a R18578 y R18650 a R18659, solo propuestas. Un autor, sin lector.

## A. A mano, antes de contar

Llamo t a la operación única y «madre» a la cuerda de t². La madre tiene supercompañeras y una SU(N) que une color y fuerza débil: SU(5) o SU(6).

**A1. El operador.** En la madre hay dos cargas conservadas:

- E_X, la carga de la fuerza X: cambia un índice débil por uno de color. Vive en la parte izquierda.
- S, la supercarga: cambia un bosón por un fermión. Vive en la parte derecha.

La operación t multiplica a cada una por −1: a E_X porque X·V = 1/2, y a S porque los tres ángulos suman una vuelta. Entonces

    G = E_X · S,   t G t⁻¹ = (−1)(−1) G = G.

*G conmuta con t.* E_X y S por separado no. `symbolic`

**A2. Qué es y qué no es.** G es el producto de dos cargas, no una carga. Una carga actúa sobre una partícula cada vez: Σᵢ Eᵢ A = 0. El producto da

    0 = Σᵢ Eᵢ Σⱼ Sⱼ A = Σᵢ (E S)ᵢ A + Σ_{i≠j} Eᵢ Sⱼ A.

Los términos i ≠ j tienen estados que t ha quitado. **No hay identidad cerrada entre amplitudes de nuestra cuerda.** G ordena la lista de estados, y no es una simetría nueva de las amplitudes. `symbolic`

**A3. Pero a nivel árbol los acoplos sí son iguales.** Una amplitud de árbol con estados de cajones pares es la misma que en la madre, salvo la normalización común. La madre tiene SU(N) y supersimetría exactas. Así que los acoplos se heredan. Para el top, con 10ₐ = (Q fermión; u, e escalares) y 10_b = (Q escalar; u, e fermiones):

| término de 10ₐ · 10_b · 5 | lo que sobrevive |
|---|---|
| Qₐ u_b H | quark, quark, Higgs: **el top** |
| uₐ Q_b H | dos escalares y el Higgs |
| Qₐ Q_b T | quark, escalar Q, gemelo T del Higgs |
| uₐ e_b T, eₐ u_b T | escalar, leptón o quark, gemelo T |

*Todos con el mismo número.* Las fuerzas tampoco cambian: el acoplo del fermión perdido λ_X es g. `symbolic`

**A4. Quién no tiene gemelo.**

- Los cajones impares: ahí p · X es un medio y la raíz X no lleva a otro estado sin masa.
- **Los singletes de SU(N)**, también los neutros que se encienden: p · X = 0. *Corrige mi última entrega: «cada escalar» vale solo para los que sienten color, fuerza débil o su U(1).*
- Las fuerzas ocultas, por lo mismo.
- Las fuerzas nuestras sí: su gemelo son los fermiones λ de las fuerzas perdidas, los 18 de la 73.

**A5. Un lazo, cajones pares.** Regla: m² = S + (3/2) C − 2F, en g² M_s² ÷ 48π². En la madre todo suma cero. Sea R el número de raíces de SU(N) que mueven al escalar, y r las que sobreviven. Las otras R − r dejan un gaugino cada una.

    fuerzas y su grupo:  (r/2 + 1) + (3/2)(r + 2) − 2(R − r) = 4r + 4 − 2R

Control: si sobreviven también las supercompañeras, (R/2 + 1) + (3/2)(R + 2) − 2(R + 2) = 0.

| SU(5) | R | r | suma |
|---|---:|---:|---:|
| **Higgs H** | 4 | 1 | **0** |
| triplete T | 4 | 2 | **+4** |
| Q | 6 | 3 | +4 |
| u | 6 | 2 | 0 |
| e | 6 | 0 | −8 |

**A6. El top.** Un producto W = A·B·H deja dos fermiones o dos escalares, nunca uno de cada. Dos fermiones cuentan −2; dos escalares, +2. En 10ₐ·10_b·5 el Higgs tiene tres parejas de cada: Qₐ u_b y uₐ Q_b. **3 · 2 − 3 · 2 = 0: el lazo del top se cancela entero.** Lo cancelan escalares con color, los gemelos. Los supercompañeros del top habrían sido otros: aquí el u escalar viene de la otra decena.

**A7. Entonces las 12 unidades.** T − H:

- cajones pares: 4 − 0 = **4** = 4 (3 − 2), la diferencia de tamaños de color y fuerza débil. Son las «2 + 2» de build-dtsplit;
- cajones impares: 8, sin deducir todavía.

**A8. Lo que apuesto antes de mirar las clases.** En las 75, H tiene suma cero en los cajones pares. Por tanto **−12, −20 y +12 son enteros de los cajones impares**, y T vale 4 + lo suyo. Si es así, el Higgs no está protegido: los impares, que no tienen gemelo, lo mueven en una cantidad del orden de diez.
