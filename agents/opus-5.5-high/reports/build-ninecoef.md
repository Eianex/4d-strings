**Qué se ha construido:** la regla de los acoplos de M65 que unen tres campos girados por t con cualquier número de campos sin girar. Da los de seis sin integral, los de nueve, y en una dirección todos los órdenes a la vez.
**Qué predicción cambia:** *corrige mi aviso anterior.* En esta parte de M65 los productos de nueve campos no rivalizan con los de seis: a los tamaños esperados pesan alrededor de un 6 % de ellos. El límite es otro: el valor total de los campos sin girar no puede pasar de la masa de Planck.
**Qué es nuevo y qué es comprobación:** nuevo aquí, la regla y su uso como tope de un vacío. Comprobación: los 648 acoplos de build-sixcoef y el borde, que sale igual por dos caminos. Conocida, la forma del espacio de los campos sin girar. **Elegido:** nada. **Sin cubrir:** los productos con seis o más campos girados.

# build-ninecoef: la regla de los acoplos de M65 y hasta dónde vale la serie

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17827 a R17829 y R17840 a R17844, solo propuestas. Un autor, sin lector, nivel árbol. Programa: [build_ninecoef.py](../scripts/build_ninecoef.py). Salida: [build_ninecoef.txt](../data/build_ninecoef.txt). Viene de [build-sixcoef](build-sixcoef.md).

## 0. Una página para el propietario

**Paso 1. El enigma.** Los acoplos de seis campos de M65 valían 0, 1, 2, 3 o 6 veces 1,861. Números tan limpios piden una razón.

**Paso 2. Un mapa mejor.** La cuerda dibuja una esfera con tres puntos marcados, los tres campos girados. Con el cambio de coordenadas adecuado, esa esfera es un tercio de una rosquilla hexagonal. Cada campo sin girar se pasea por ella con la misma probabilidad en todas partes.

- Un campo añadido multiplica por Λ = 2,235. Es el área de la rosquilla, en su unidad.
- Dos campos añadidos: Λ².
- Tres campos añadidos: Λ³ = 11,17.

**Paso 3. De dónde sale el sexto.** Tres campos se pueden poner en 6 órdenes: 3 × 2 × 1. Cada orden aporta +1, −1 o 0. Si solo aporta uno, el acoplo es Λ³ × 1/6 = *1,861*. Si aportan dos, el doble. Si se cancelan, cero. No hace falta ninguna integral. La regla acierta los 648 acoplos de este tipo.

**Paso 4. Nueve campos.** Con seis añadidos hay 720 órdenes. El acoplo es Λ⁶ × (número entero) ÷ 720 = 0,173 × (número entero). En una muestra salen 0, 4, 8, 12, 20, 28 y 40. El más pequeño que no es cero vale 0,69.

**Paso 5. Todos los órdenes.** En una dirección sencilla la serie entera se conoce. Con S proporcional al cubo del valor:

  1 + S/6 + S²/180 + S³/5670 + …

Cada término es bastante menor que el anterior, hasta llegar al borde.

**Paso 6. El borde.** Llamo u al valor total de los campos sin girar de un plano, dividido por la masa de Planck.

- u = 0,3: seis campos pesan un 8 % de tres; nueve, un 1,6 % de seis.
- u = 0,56: seis pesan la mitad de tres. *Aquí pongo el límite de confianza.*
- u = 1: *borde.* La serie deja de sumar y el espacio de valores se acaba.

**Paso 7. ¿Y M65?** En sus vacíos guardados u vale 0,31 de mediana. Si los valores suben 1,5 veces, 0,47. Sigue por debajo de 0,56 en 40 de los 57. *M65 no queda descartado por esto.*

**Qué decide esto.** Hay un tope fácil para cualquier vacío guardado: sumar los cuadrados de los campos sin girar de cada plano y comparar con la masa de Planck. Por encima de 0,56 no me fiaría. Por encima de 1 no hay vacío.

## A. Escrito antes

**Variable.** y = g √α′ v, con v el valor de un campo. En la unidad U de build-m65two, y = 0,433 g v̂: 0,570 v̂ con x = 14,5 y 0,485 v̂ con x = 20.

**Pesos.** Con todos los valores iguales y un producto de cada clase:

- tres campos: 1;
- seis campos: ν y³, con ν = 1,861 × (0, 1, 2, 3 o 6);
- nueve campos: ρ y⁶, con ρ por calcular.

**Dónde pesan igual.** Seis como tres: y = ν^(−1/3). Para ν = 1,861 es y = 0,81, es decir, v̂ = 1,43 (x = 14,5) o 1,67 (x = 20). Nueve como seis: y = (ν/ρ)^(1/3).

**«La serie vale»** quiere decir: cada orden pesa como mucho la mitad del anterior. Con ν = 1,861, el paso de tres a seis pide v̂ < 1,13 (x = 14,5) o 1,33 (x = 20). El de seis a nueve pide v̂ < (ν/2ρ)^(1/3) ÷ (0,433 g). *Con muchos campos encendidos se suman muchos productos y el límite baja.* Hay que dar también el límite para la suma.

**Pasa** si una regla da los 648 acoplos de tres campos sin girar y tres de t ya calculados, sin integral, y la misma regla da uno de nueve campos.
**Falla** si la regla no reproduce alguno. Entonces digo cuál y paro.

## B. El cálculo

**La regla** (simbólico). Tres campos t en ∞, 1 y 0 y n campos sin girar, U, integrados.

1. *Derecha.* Los U llevan ∂Z del mismo tipo, sin polos entre ellos. Junto a tres giros de un tercio, cada uno es la única forma posible: dw = [z(1 − z)]^(−2/3) dz. El resto es una constante R. Los tres planos dan la misma forma.
2. *Izquierda.* Los productos de momentos dan Π dw por una función racional L, con polos simples como mucho cuando dos U se encuentran. No puede haber polo doble: haría falta que dos U tuvieran cargas opuestas, y todos llevan 1/3 bajo t.
3. *La medida* es Π |dw|², igual para todos los U. Se puede cambiar L por su media sobre los n! órdenes.
4. Esa media es simétrica. Un polo simple en z₁ = z₂ cambia de signo al intercambiarlos, así que desaparece. En 0, 1 e ∞ tampoco hay. *Una función sin polos es una constante.*

  ν = R (A/2π)ⁿ × (media de L sobre los órdenes, en puntos cualesquiera)

A = ∫ |z(1 − z)|^(−4/3) d²z = π [Γ(1/3)/Γ(2/3)]³ = 24,33. Cada cambio de imagen lleva 1/√3, así que cada U aporta

  Λ = A ÷ (2π√3) = Γ(1/3)³ ÷ (2√3 Γ(2/3)³) = 2,23526.

*Es la misma Λ de higher-couplings, y 1,861 = Λ³/6 queda probado para este tipo de productos.* Desarrollando L por orden de distancias, cada orden da un entero. Por eso el acoplo es Λⁿ × entero ÷ n!.

**Comprobación** (numérico, orden `rule`). Los 648 productos U U U t t t: 108 de tamaño 0, 432 de tamaño 1 y 108 de tamaño 2. Coinciden todos con la tabla, y los signos, salvo nombres. La media calculada en dos juegos de puntos al azar difiere en 10⁻¹⁵.

**Los 717 ceros.**

| Productos | Ceros | Razón |
|---|---:|---|
| U U U t t t | 108 | los órdenes se cancelan (regla) |
| seis U | 84 | sin campos girados, ∂Z sería una forma sin polos en la esfera, y no existe ninguna |
| seis t | 486 | *sin explicar* |
| con la segunda operación | 39 | *sin explicar*; la regla no los cubre |

Hay además una regla de planos para Uⁿ t t t (simbólico): los números de U en los tres planos son todos múltiplos de 3, o todos dan resto 1 al dividir por 3.

**Nueve campos** (numérico, órdenes `nine`, `sample` y `direct`)

- Muestra de 150 productos de nueve campos distintos permitidos por los planos: 121 son cero. Los demás valen Λ⁶/720 por 4, 8, 12, 20, 28 o 40. Son de 0,69 a 6,9.
- Un ejemplo: 84, 89, 99, 106, 134, 154, 183, 223, 256. Regla: −3,465. Promedio directo sobre seis posiciones, sin usar la simetría: −3,52 ± 0,37. *Es una prueba al 10 %.*
- Sin intercambio de partículas sin masa: L solo tiene polos simples.

**Todos los órdenes en una dirección** (simbólico, comprobado con números; orden `flat`). Tres U de un mismo plano con cargas que suman cero y valores iguales equivalen, en otras coordenadas, a cambiar la forma de un plano. El acoplo de t t t es entonces una función conocida en el punto hexagonal:

- W = F(1/3, 1/3; 2/3; x), con F la serie hipergeométrica;
- u ∝ x^(1/3) F(2/3, 2/3; 4/3; x) ÷ F(1/3, 1/3; 2/3; x), y u = valor total ÷ M_P;
- S = (2Λu/√3)³ = 17,19 u³.

Da 1 + S/6 + S²/180 + S³/5670 + … Dos controles independientes:

1. La regla de los órdenes da, para esos tríos, 1/6 y 4/720 = 1/180. Coinciden los 16 mirados.
2. El borde u = 1 debe caer en x = 1. Por funciones Gamma pide S = 17,1946 u³, y la Λ de seis campos da 17,1946.

Otros tríos dan 0 en seis campos y −12/720 en nueve: es otra función, sin identificar. *Curiosidad:* multiplicados por (3k)!, los coeficientes son 1, 1, 4, 64, 23104, 1537600…, todos cuadrados.

**¿Son potencias de v/v₀?** A grandes rasgos sí, con v₀ = M_P exacto como radio. En potencias de u³ los coeficientes son 1; 2,87; 1,64; 0,90; 4,2; 1,8. No crecen ni bajan de forma regular, y eso es normal cerca de un borde.

| | 1/α = 14,5 | 1/α = 20 |
|---|---:|---:|
| u = 1, el borde, en la unidad de build-m65two | 3,51 | 4,12 |
| u = 0,56, seis campos pesan la mitad que tres | 1,96 | 2,30 |
| lo mismo para tres campos iguales en un plano, cada uno | 1,13 | 1,33 |
| lo mismo para nueve campos iguales en un plano, cada uno | 0,65 | 0,77 |

El número nueve es el de campos U neutros de cada plano grande del conjunto 18. Frente a los topes por campo, con nueve encendidos: *0,5 cabe (u = 0,43); 0,8 ya no es de fiar (0,68); 1,2 pasa del borde con 1/α = 14,5 y llega a 0,87 de él con 20.* La incertidumbre es la del reparto entre campos, no la de v₀.

**Los vacíos guardados** (numérico, orden `sizes`; u es la mayor norma de la matriz de planos por cargas)

| 1/α | Valores | u menor, mediano, mayor | Por encima de 0,56 |
|---:|---|---|---:|
| 14,5 | como están | 0,11; 0,31; 0,44 | 0 de 57 |
| 14,5 | por 1,5 | 0,16; 0,47; 0,66 | 17 de 57 |
| 20 | como están | 0,09; 0,26; 0,37 | 0 de 57 |
| 20 | por 1,5 | 0,14; 0,40; 0,56 | 0 de 57 |

Con u = 0,47, seis campos pesan un 30 % de tres, y nueve un 6 % de seis. *El 1,5 es una estimación.* Los vacíos nuevos los resuelve build-m65three.

**Lo que sí corrige antes** (literatura; no la he abierto de nuevo). El espacio de los U tiene energía cinética K = −M_P² log det(1 − uu†). Cambia la de los campos en una fracción de orden u²: un 10 % con u = 0,31 y un 22 % con 0,47. build-m65two usa la forma simple. *Para u pequeño, esta corrección es mayor que la de seis campos.*

## C. Consecuencia para otras cuerdas

*Argumento físico, sin rehacer nada.*

- **El borde es general.** En una cuerda con giros en tres planos, los valores planos de los campos sin girar de cada plano forman un espacio con el mismo K. Su norma total no pasa de M_P. En la unidad de la cuerda, y = g √α′ v < 2.
- **La confianza,** con giro (1, 1, 1)/3 a la derecha: y < 1,12 para la norma de cada plano. Con N campos iguales, cada uno por debajo de 1,12 ÷ √N.
- **M61, M62 y M56:** el borde vale si sus campos encendidos sin girar forman direcciones planas. El 0,56 *no* se traslada: su giro es otro, y la función también. Hay que sumar los cuadrados de sus U por plano y compararlos con M_P. No lo he hecho.
- **Los campos girados no entran en este límite.** Si un vacío se apoya sobre todo en ellos, esto no dice nada.

## D. Límites

- La regla cubre t t t con cualquier número de U. Quedan fuera los productos con seis o nueve t y los de la segunda operación. *En M65 hay muchos t encendidos:* el efecto de U U U con seis t no está calculado y podría ser mayor.
- El borde está probado para direcciones en las que los U se pueden llevar a la vez a la forma de un plano. Con U que no conmutan es un argumento.
- La muestra de nueve campos no es un censo.
- Nivel árbol. Un autor. No se ha pasado ningún test, ni Lean, ni CI. Sí `ruff`.

## E. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17827 | In M65 the coupling of three class-t fields to n untwisted ones is Lambda^n times an integer over n!: the average of the left movers over orderings, with no integral | symbolic |
| R17828 | The rule gives all 648 couplings U U U t t t of set 18, zeros included; 1.861 = Lambda^3/6 with Lambda = Gamma(1/3)^3/(2 sqrt 3 Gamma(2/3)^3) the area of the hexagonal torus | symbolic, checked numerically |
| R17829 | 192 of the 717 vanishing six-field couplings are explained: 108 by cancelling orderings and 84 because no form without poles exists on the sphere; 525 are not | symbolic |
| R17840 | Nine-field couplings U^6 t^3 are Lambda^6/720 = 0.173 times an integer; in a sample of 150 the integers are 0, 4, 8, 12, 20, 28, 40 | symbolic rule, numerical sample |
| R17841 | Along a closed triple of one plane the t t t coupling is known to all orders, 1 + S/6 + S^2/180 + S^3/5670 + ..., and its radius is the untwisted value M_P | symbolic, checked numerically |
| R17842 | Six-field terms reach half the three-field ones at 0.56 M_P of untwisted norm per plane, 1.96 units of build-m65two at 1/alpha = 14.5 and 2.30 at 20 | symbolic for that direction |
| R17843 | The 57 stored vacua of set 18 have untwisted norm 0.09 to 0.44 M_P; scaled by 1.5, up to 0.66 | numerical |
| R17844 | Any stored vacuum with a turned right side must keep the flat untwisted norm of each plane below M_P | heuristic |

R17845 a R17849 quedan libres.

## F. Siguiente paso exacto

*Un producto de nueve campos con seis t y tres U.* Es lo que falta para saber si la serie vale en M65. La esfera con seis giros ya no es un trozo de rosquilla, así que la regla no sirve. Primero, a mano: por qué se anulan los 486 productos de seis t. Si es por una simetría, puede que anule también los de nueve, y entonces el límite de aquí sería el de todo M65.

**Mapa**

| Modelo o idea | Estado | Razón |
|---|---|---|
| M65 | en estudio, sin descartar | la parte sin girar de la serie converge a los tamaños esperados; falta la de seis t |
| Límite de valores en cuerdas con giro a la derecha | nuevo, como criterio | norma sin girar por plano: fiable hasta 0,56 M_P con giro de orden tres; borde en M_P |

**31 de diciembre de 2026, más tarde.** [build-allorders](build-allorders.md) suma la serie entera y explica los 486 ceros de seis t. También precisa la constante derecha R: no siempre es ±1; con seis campos sin girar en un plano es ±2. Los números de aquí ya la incluían. Seis t con un campo sin girar de cada plano sí se acoplan.
