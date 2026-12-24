# Los seis acoplos de orden 5 de S5c

> **Corrección del 24 de diciembre de 2026 (R6199).** No todos los conjuntos de vevs piden dos condiciones sobre los módulos: 32 de los 384 resuelven F = 0 hasta orden 5 con v1·z = 0 y nada más, y otros 32, sus espejos, con v2·z = 0.

Tarea `six-couplings`, opus-5.5-high (Opus 5.6). Continúa [`s5c-decision.md`](s5c-decision.md).

> **Corrección del 24 de diciembre** ([`s5c-top.md`](s5c-top.md), R6194). Los toros 0, 6, 7 y 8 tienen un bosón W casi sin masa que la lista de este informe no miraba. No están controlados. De los ocho toros fiables quedan cinco: 1, 3, 9, 11 y 13. El mejor de las tablas, el 0, no cuenta. Con los cinco: masas iguales, fallo de 2,6 a 4,1; en la caja pasan dos, el 9 y el 11, con el 5 % como mucho y un mínimo de 1,56. El top de 0,06 tampoco es una propiedad del modelo: el programa guardaba la solución de vevs más pequeños. El texto de abajo queda como se escribió.

## 0. Regla de parada, fijada antes de calcular

No se cambia después. **S5c se aparta si se cumple una de las dos:**

* (i) ningún punto del toro del plano 3 dentro de la región controlada cumple la condición sobre los módulos;
* (ii) en los módulos resueltos, con m_S = m₃/₂ y moviendo las masas sobrantes como mucho un factor 3, a 1/α₁ le siguen faltando más de 2 unidades.

«Con charm ligero», que pedía el informe anterior, deja de ser requisito: ese acierto resultó ser casualidad ([`down-leptons-s5c.md`](down-leptons-s5c.md)).

«Región controlada» quiere decir aquí: el estado del toro más ligero acoplado a los vevs pesa más que g_st|s| de esos vevs, que es el criterio con el que `large-torus-s5c` y `down-leptons-s5c` juzgaron el desarrollo en vevs. Se fija ahora, antes de tener ningún acoplo.

«Vev» es el valor de un campo en el vacío. «Orden n» es un término con n vevs. W es el superpotencial. F = 0 y D = 0 son las condiciones para que el vacío no rompa la supersimetría. z son los cuatro módulos complejos del toro del plano 3, con z = 0 en el punto racional. m_S es la masa común de las superpartículas y m₃/₂ la del gravitino. Los «sobrantes» son dos octetes de color, dos tripletes débiles y un par (3,2). Las masas y los vevs van en unidades de 1/√α′.

## 1. Resultado

**Veredicto por la regla: S5c no se aparta, pero pasa solo en una parte pequeña de la caja de masas y en 2 o 3 de los 8 toros resueltos.** No es un ajuste de las fuerzas.

1. **Los acoplos se pueden calcular y no necesitan nada nuevo.** Son del mismo tipo que el del top. Dos métodos dan el mismo valor en tres toros.
2. **Los signos no son libres.** En z = 0 los tripletes de campos forman un SU(3) de gauge real, y él fija que κ = −1. Los 18 acoplos son tres funciones, con los campos permutados.
3. **La condición sobre los módulos se cumple en dos hiperplanos del toro sin estados sin masa**, v₁·z = 0 y v₂·z = 0. Al resolver F entero **aparece una segunda condición**. Las dos juntas dejan una familia de toros con |z| entre 0,75 y 1,4.
4. **Hay vacíos con los acoplos calculados, no sorteados.** He resuelto F = 0 y D = 0 en 8 toros. En ellos el estado más ligero pesa entre 1,3 y 3,3 veces g_st por el vev mayor, así que el criterio de control se cumple. **(i) no aparta a S5c.**
5. **Con las masas sobrantes iguales a m_S, a 1/α₁ le faltan de 2,3 a 4,1 unidades en los ocho.** Ninguno pasa. Al mover las masas un factor 3, el mejor toro baja a 1,27. **(ii) tampoco lo aparta, por el margen que permite la regla.**
6. **Los Yukawas salen mal en ese vacío.** El top queda en 0,06 en vez de 0,5, y el charm en la mitad del top en vez de tres milésimas. El protón no da problemas.

**Mi lectura.** El vacío existe, y es lo positivo. Las fuerzas dependen ahora de una sola cosa: cuánto pesan los octetes, los tripletes y el par (3,2). No merece más trabajo de S5c hasta que se sepa.

## 2. Los acoplos

Los 18 términos de orden 5 son tres grupos de seis:

| grupo | campos fijos | tripletes que se permutan |
|---|---|---|
| 1 | 5, 33 | (7, 8, 9), (21, 23, 25), (27, 28, 29) |
| 2 | 6, 31 | (7, 8, 9), (22, 24, 26), (27, 28, 29) |
| 3 | 20, 35 | (21, 23, 25), (22, 24, 26), (27, 28, 29) |

**Cómo se calculan.** Cada término tiene un campo de θ² y cuatro de θ. Eso da una superficie auxiliar de género 1, la misma del top. Los dos cambios de imagen van en los planos 2 y 3. *Numerical.*

| comprobación, \|I\| de 5·7·23·29·33 | z = 0 | \|z\| = 0,2 | \|z\| = 0,5 |
|---|---:|---:|---:|
| por clases de D₄ | 111,25 | 115,20 | 74,93 |
| corrientes sobre otros dos pares de campos | 111,25 | 115,20 | 74,93 |
| segundo método, fórmula cerrada | 111,25 | 115,20 | 74,93 |

**El SU(3) que lo ordena.** En z = 0 hay un SU(3) de nivel 2 cuyos bosones llevan un campo de cada triplete a otro. El único invariante de tres tripletes es ε_abc. Por eso, para cada grupo,

c_abc(z) = signo(abc) · F(z movido por la permutación),

con una sola función F. Lo he comprobado calculando los 18 por separado: el error es de 0,2 % como mucho. *Numerical; el argumento de grupo es symbolic.*

* Los grupos 1 y 2 valen 111 en z = 0. El 3 se anula allí y empieza como zᵀSz.
* `s5c-decision` sorteaba estos acoplos y probaba los dos signos de κ. **Solo vale κ = −1**, y la condición se cumple ya en z = 0, pero allí el SU(3) está sin romper.

## 3. Las dos condiciones

Llamo R al cociente c₁₀₂c₀₂₁c₂₁₀ / (c₀₁₂c₁₂₀c₂₀₁). Para que se anulen F de 23, 24 y 28 hace falta R = −1 en el grupo 3.

| dónde | \|1 + R\| del grupo 3 | ¿estado sin masa? |
|---|---:|---|
| toro genérico, \|z\| = 0,5 | 4,1 | no |
| nᵢ·z = 0, tres hiperplanos | 0 | sí, un bosón W del SU(3) |
| m·z = 0 | 2·10⁻⁴ | sí, un SU(2) |
| **v₁·z = 0 y v₂·z = 0** | **2·10⁻⁵ y 5·10⁻⁴** | **no** |

En v₁ se anula también la del grupo 1, y en v₂ la del grupo 2. Los hiperplanos con estados sin masa no cumplen mi criterio de control, fijado antes de calcular.

**La segunda condición.** En v₁ las tres ecuaciones de orden 5 que tocan a F de 5 se cancelan solas. Entonces los términos de orden 4 de F₅ tienen que anularse también, junto con los de F₃. Eso pide que dos cocientes de acoplos de orden 4 coincidan. En v₂ pasa lo mismo con F₆. A primer orden en z solo se cumple con un W sin masa; con |z| cerca de 1 hay otras soluciones. *Numerical.*

De 24 búsquedas, 15 acabaron en un toro con las dos condiciones. No es una lista completa.

**Los 384 conjuntos de vevs.** Los 48 que `local-s5c-check` recomienda mirar primero son los de este tipo: seis grupos de ocho, imagen del que resuelvo al permutar tripletes y grupos. Solo he hecho cuentas en uno. **Con los acoplos reales piden dos condiciones, no una.** Los otros 336 piden también la del grupo que les toque, y más.

## 4. Los vacíos

El conjunto es {8, 10, 11, 20, 21, 22, 25, 26, 27, 29, 31, 33, 35, 38, 40}. De los 15 toros:

| | número |
|---|---:|
| con un estado de masa menor que 0,2, sin intentar | 1 |
| sin solución encontrada | 2 |
| con solución, pero los acoplos no han convergido (la malla falla hasta un 10 %) | 4 |
| **con solución fiable** | **8** |

En los ocho, todas las ecuaciones F de orden 3 y 4 se cumplen a 2·10⁻³ de su término mayor, y D a 10⁻¹⁵. No hay más términos hasta orden 17. En el mejor toro he repetido con mallas más finas: las condiciones se mantienen (1·10⁻³ y 2·10⁻⁶) y los acoplos cambian un 0,3 %.

* Los vevs van de 0,01 a 0,20.
* El par D–dᶜ y el par H_u–L más ligeros quedan entre 10⁻⁷ y 5·10⁻⁵. Esas masas siguen usando acoplos al azar.

## 5. Las fuerzas, con m_S = m₃/₂

Dos lazos, umbrales calculados en cada toro, 4 sorteos de las masas de los pares. La caja: cada una de las cinco masas sobrantes entre m_S/3 y 3 m_S. «Parte que pasa» reparte las cinco masas por igual en logaritmo; ese reparto es una elección, no un resultado.

| toro | \|z\| | masas iguales: fallo en 1/α₁ | en 1/α₃ | mínimo de 1/α₁ en la caja | parte con \|1/α₁\| < 2 | y además \|1/α₃\| < 1 |
|---|---:|---|---|---|---|---|
| **0** | 0,84 | −2,5 a −2,3 | −0,6 a +0,1 | **−1,5 a −1,3** | **8–21 %** | 7–20 % |
| 9 | 0,97 | −2,9 a −2,6 | +0,2 a +1,0 | −1,9 a −1,6 | 0,1–5 % | 0,1–1,4 % |
| 11 | 1,06 | −3,1 a −2,9 | −0,6 a −0,3 | −2,1 a −1,9 | 0–0,04 % | igual |
| 8 | 1,20 | −3,3 a −3,1 | −1,1 a −0,4 | −2,2 a −2,1 | 0 | 0 |
| 1 | 1,36 | −3,2 a −3,1 | +0,5 a +0,8 | −2,2 a −2,0 | 0 | 0 |
| 7 | 1,22 | −3,4 a −3,2 | −1,2 a −0,5 | −2,4 a −2,1 | 0 | 0 |
| 3 | 1,40 | −3,9 a −3,8 | −1,0 a −0,8 | −2,8 a −2,7 | 0 | 0 |
| 13 | 1,23 | −4,1 a −3,9 | −1,4 a −0,8 | −3,1 a −2,9 | 0 | 0 |

m_S sale entre 6·10¹⁰ y 2·10¹¹ GeV, y g_st, alrededor de 1,4.

* **Dónde pasa.** Con los tripletes ligeros, cerca de m_S/3, y el par (3,2) pesado, cerca de 3 m_S. Multiplicar los dos tripletes por 3 empeora el fallo de 1/α₁ en 0,55. Multiplicar el par (3,2) por 3 lo mejora en 0,47.
* **Los octetes solo mueven 1/α₃:** +1,1 al multiplicarlos por 3. Por eso 1/α₃ se puede ajustar aparte, y en el toro 0 puede ser cero a la vez que 1/α₁ queda en −1,3.
* **Los dos fallos no pueden ser pequeños a la vez.** El menor valor posible del peor de los dos es 1,3.
* **Un rincón favorable no es una predicción.** El reparto real de masas no está calculado. Lo estudia la sesión hermana.
* **El toro no arregla las fuerzas.** Con masas iguales, el fallo aquí es igual o mayor que el de `s5c-decision` en A = 25 (de −2,9 a −2,2). El margen viene de las masas.

*Numerical con masas de los pares al azar; heuristic en m₃/₂, que usa la fórmula del condensado oculto.*

## 6. Yukawas y protón en esos vacíos

| toro | dos entradas up a orden 2, en M_s | cociente |
|---|---|---:|
| 0 | 0,058 y 0,027 | 0,47 |
| 9 | 0,011 y 0,005 | 0,46 |
| 11 | 0,032 y 0,028 | 0,87 |
| medido, top y charm | 0,5 y 0,0015 | 0,003 |

* **El top sale nueve veces débil y el charm, demasiado cerca de él.** En z = 0 las dos entradas son iguales por el SU(3), y el toro no las separa bastante. No he buscado el toro que más las separe. *Numerical, a orden 2.*
* **Bottom y tau** también empiezan a orden 2, así que tienden a pesar como el top. No he calculado sus integrales aquí.
* **Protón.** La paridad de materia prohíbe udd, QLd y LLe a todo orden, y el par oculto es par, así que el condensado no la rompe. QQQL y uude empiezan a orden 4. Con vevs de 0,12, coeficiente 1 y superpartículas de 6·10¹⁰ GeV, la escala efectiva es de unos 10¹⁷ GeV. El límite experimental pide unos 10¹⁶. *Heuristic: un coeficiente cien veces mayor lo dejaría en el borde.*

## 7. Lecciones generales

1. **Antes de sortear un acoplo, mirar qué simetría tiene en el punto racional.** Aquí un SU(3) fijaba todos los signos y añadía una condición. Con acoplos al azar no se ve ninguna de las dos cosas.
2. **Contar condiciones con coeficientes genéricos se queda corto** cuando los coeficientes están relacionados.
3. **Las masas de los adjuntos y del (3,2) mandan más que el toro.** En ocho toros los umbrales mueven 1/α₁ entre −0,5 y +0,8. Un factor 3 en las masas mueve ±1. Es otro argumento para la clase sin octetes forzados de `next-class`.

## 8. Estado y límites

| afirmación | estado |
|---|---|
| los 18 acoplos y sus relaciones | numerical, dos métodos en tres toros para uno de ellos |
| κ = −1 | symbolic en z = 0; numerical fuera |
| dónde se cumplen las dos condiciones | numerical |
| vacíos con F y D nulos hasta orden 16 | numerical, con F calculado hasta orden 4 y reglas de selección para el resto |
| fuerzas | numerical con masas de pares al azar; m₃/₂ heuristic |
| protón | heuristic |

* Es una muestra de 8 toros en un conjunto de vevs. Puede haber toros mejores o peores.
* No he buscado ceros de 1 + R lejos de los hiperplanos que da el desarrollo en z.
* El criterio de control supone un acoplo de tamaño g_st con el estado ligero. En el toro 0 el margen es solo de 1,3.
* F a orden 17 no se anula y no la he corregido. Dilatón y familia de toros siguen sin fijar.
* «No hay vacío a todos los órdenes» (`s5c-decision`) descansa en 387 coeficientes de orden 18 y 20 que nadie ha calculado.

## 9. Títulos para el registro

1. *S5c: the eighteen couplings of order five are three functions of the plane-3 moduli; at the rational point a level-2 SU(3) gauge group fixes their relative signs* (numerical)
2. *S5c: F = 0 with the computed couplings needs two conditions on the plane-3 moduli; both hold on a family of tori without massless charged states, where vacua with F = D = 0 through order 16 are found* (numerical)
3. *S5c with m_S = m_3/2 in eight such vacua: 1/alpha_1 misses by 2.3 to 4.1 with equal leftover masses; within a factor 3 of m_S the miss falls below 2 only in part of the box, in three of the eight, and never below 1.27* (numerical)
4. *S5c, up quarks in those vacua: the two entries of order two are 0.01-0.06 and within a factor 2.2 of each other, so top and charm are not reproduced* (numerical)

## 10. Siguiente paso

Calcular cuánto pesan octetes, tripletes y el par (3,2) respecto a m₃/₂ (lo tiene la sesión hermana, `soft-masses`). **Si los tripletes no salen más ligeros que m_S y el (3,2) más pesado, S5c queda apartado por las fuerzas.** Si salen así, el problema siguiente es el top.

## 11. Reproducir

```bash
export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics OPENBLAS_NUM_THREADS=1
S=agents/opus-5.5-high/scripts/e6_six_couplings.py
python $S TORUS.pkl couplings --save
python $S TORUS.pkl region ORB5.pkl --save     # 1 h
python $S TORUS.pkl vacua --save               # 40 min
python $S TORUS.pkl box --save                 # 30 min
python $S TORUS.pkl yukawas --save
```

Datos: [`e6_six_couplings.json`](../data/e6_six_couplings.json). Comprobado: `ruff check` y una ejecución de cada modo. `region` paró a las 24 búsquedas y guardé esas filas a mano desde su salida; el programa hace ahora esas mismas 24.
