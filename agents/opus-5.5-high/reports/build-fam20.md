# build-fam20: las tres familias de D20

*En curso. La sección A se escribe y se sube antes de calcular ninguna matriz.*

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18272 a R18279 y R18310 a R18319, solo propuestas. Un autor, sin lector.

## A. A mano, antes de las matrices

### A1. Qué se permite sin supercompañeras

Con supercompañeras una masa sale de un superpotencial: un producto de campos, nunca de sus conjugados. Sin ellas un término de masa es

    f · f′ · φ₁ … φₙ · φ*ₙ₊₁ … φ*ₘ

Las reglas que siguen contando son estas. `symbolic`

1. **Cargas.** La suma de todos los pesos de la izquierda es cero. Un conjugado entra con el signo cambiado.
2. **Sectores.** Los pasos de V, W y s suman cero. Va incluido en la regla 1, porque el sector se lee en el peso.
3. **Planos.** A la derecha, dos fermiones llevan 1/2 en cada plano y cada escalar lleva una unidad en uno. Con m escalares hay m − 1 cambios de forma, y cada uno mueve una unidad en un plano. Los conjugados mueven al revés.

Qué cambia:

- *Se pierde* la regla "solo campos". Las cargas continuas de los planos dejan de mandar, porque φ φ* las anula.
- *Se queda* todo grupo finito de cargas. Un conjugado lleva la carga opuesta y un campo encendido lleva carga cero: ninguno de los dos la rompe.
- **Un solo Higgs basta.** H da masa a los quarks up, y H* a los down y a los leptones. Con supercompañeras hacían falta dos.

### A2. Números de la regla

Sea q la carga finita que queda en el punto con los 48 + 5 campos encendidos. Hay masa, a algún orden, si y solo si

| Matriz | Condición |
|---|---|
| up | q(Q) + q(u) + q(H) = 0 |
| down | q(Q) + q(d) − q(H) = 0 |
| leptones | q(L) + q(e) − q(H) = 0 |

- Sumando las dos primeras, q(u) + q(d) = −2 q(Q): *H ya no aparece.* Que una familia tenga masa up y masa down a la vez no depende del Higgs.
- SU(4) × SU(2)_R pone u, d, e y ν en el mismo bloque antes de encender los cinco que rompen. Ahí q(u) = q(d) salvo la parte de SU(2)_R. *Si los cinco no llevan carga de orden tres, la regla no puede distinguir quarks de leptones.*
- Con orden tres hay 27 repartos (Q, u, H). Una matriz up tiene rango 3 solo si las cargas de las tres Q y las de los tres u casan con H una a una.

### A3. Bottom y tau

SU(4) da m_b = m_tau en M_R a primer orden. El segundo Higgs del mismo bloque da además un número común para b y t, que la mezcla del Higgs ligero puede bajar. Un lazo, sin supercompañeras, con el tau puesto en su valor (`numerical`, orden `btau`):

| M_R en GeV | m_b en la Z | fallo | m_b/m_tau que haría falta en M_R |
|---|---:|---:|---:|
| 5 · 10¹⁰ | 3,8 | +33 % | 0,75 |
| 10¹² | 4,0 | +41 % | 0,71 |
| 2 · 10¹³ | 4,2 | +48 % | 0,67 |

El dato es 2,85 GeV. Con las parejas ligeras de D20 el fallo sube a +37, +46 y +56 %. **La igualdad exacta falla, y se dice antes de la cuerda.** Hace falta una corrección de un 30 % que sienta SU(4) rota.

También hace falta y_b/y_t = 0,014 en M_R. *Con x cerca de 1 las potencias de x no lo dan; v = M_R/M = 2 · 10⁻⁶ se queda muy corto.* Las dos escalas de D20 dejan un hueco entre 10⁻² y 10⁻⁶.

### A4. Los quarks de más

Un quark nuevo de masa m decae en un quark ligero y un Higgs si su acoplamiento y supera (`symbolic`, orden `life`):

| m en GeV | y mínimo para 0,1 s | si solo hay choque de cuatro fermiones, energía máxima |
|---|---:|---:|
| 10⁴ | 2 · 10⁻¹³ | 7 · 10⁹ |
| 7 · 10⁵ | 2 · 10⁻¹⁴ | 10¹² |
| 6 · 10⁶ | 7 · 10⁻¹⁵ | 2 · 10¹³ |

*Un quark de más que tenga los mismos números que d y se mezcle con él decae de sobra.* Hasta v² = 4 · 10⁻¹² basta. Si la regla prohíbe la mezcla a todos los órdenes, un intercambio pesado no llega con m = 10⁴.

### A5. Qué la mata

1. Una familia sin masa a ningún orden, para los 21 Higgs.
2. Un fermión de color que viva más de 0,1 a 1 s.
3. Un proceso rápido del protón por los campos de esas energías.

Una masa que sale, pero demasiado pequeña por los tamaños x y v, *también la mata como modelo de las masas*. No es lo mismo que la muerte 1, y lo diré aparte.
