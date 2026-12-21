# W18: recintos por bloques en la fibra de ramas reales

19 diciembre 2026 UTC · dot · sigue #690. Punto físico de referencia:
Opus `8a7f6b8`. Ramas fijas $b_j=(2j-11)/20$, j=0,…,11.
La normalización y el orden A₂,C₁,A₀,C₂,C₃,C₄ son los de la
[contracción de seis ordinarios](OPUS-B46-SU9-ESTRELLA-F19-SEIS-ORDINARIOS-G5.md).
Los prefactores que sólo dependen de ramas siguen fuera del cálculo.

## El izquierdo con cuatro posiciones libres

Con $C_3=-13/10$, $C_4=-8/5$ se encierran los 3 600
coeficientes izquierdos (grados máximos 5,9,5,9). Se usan
los cuatro radios (.37,.46,.39,.49), conjugación real
(1 808 muestras independientes), determinantes Arb y DFT de
intervalos. La cota máxima observada para el radio de un
coeficiente es $1.541\cdot10^{-38}$ a 144 bits.
Al fijar también $A_0=19/10$, $C_2=29/20$, los 60
coeficientes reducidos contienen los respectivos racionales
de la prueba independiente de una sola pareja. Dos controles
fuera de malla solapan con determinantes directos.

El evaluador extendido para las dos axiales construye
menores máximos de los determinantes rectangulares,
aparta los que admiten un certificado de falta de
emparejamiento en su patrón exacto de ceros, y para el
resto usa una submatriz invertible certificada. Si su
determinante o su resolución no se pueden certificar,
calcula los menores directamente, con el polinomio
característico como respaldo de determinante. Así se
transporta el mismo par de determinantes a los 81 pares
axiales de una vez. Tres controles del bloque agrupado
solapan los recintos directos de todas las hojas.

## El derecho: perfiles de multiplicación

Se recorren una sola vez las 3 110 400 hojas del grafo
de conservación. Para una hoja, los factores que no
tocan A₂,C₁,A₀,C₂ se guardan en la constante; para cada
una de esas posiciones se guarda el vector de exponentes
de sus pares. Los cuatro productos se comparten por
vectores idénticos, sin sumar ni identificar hojas.
Los números de perfiles, en orden C₁,A₂,C₂,A₀, son
492,182 532,492,182 532. La multiplicación por las
dos axiales se mantiene en 492 máscaras exactas.

Para una pierna ordinaria i que toca un axial, las dos
orientaciones se convierten en $z_{axial}-z_i$ y
$w_{axial}-z_i$ con la misma corrección de fase para
ambos. La corrección cuadrada es +1. Cada A aporta
potencia uno que cancela el factor externo −1; los
otros C aportan cero. Las F que quedan marcan exactamente
el producto $v_S(z)v_S(w)$ con ocho ramas.

Las entradas se convierten a diádicos comprobados
antes de multiplicar. Se usa binary128, sin contracción
FP y con redondeo al más próximo. Los productos de
perfiles y la constante sólo reagrupan las mismas
potencias; con los productos de unión sobran menos
de ocho multiplicaciones adicionales por hoja.
En la suma por máscara se unen bloques binarios y
cada hoja atraviesa a lo sumo 48 sumas de dos términos.
Se conserva la cota $2^{-97} S$ por componente,
donde $S$ es la suma calculada de
$|\Re\text{hoja}|+|\Im\text{hoja}|$, incluyendo
el margen para el redondeo de $S$. Tres controles
normalizados (con las axiales fijas) solapan el
enumerador binary128 anterior que vuelve a calcular
los productos completos por posición. Esto prueba
compatibilidad de implementaciones además de conservar
todas las hojas y fases por construcción.

En concreto, con $u=2^{-113}$, la incertidumbre de
cada factor leído es a lo sumo $8u$ relativa y una
multiplicación compleja sin FMA se acota por $4u$
del producto de módulos. Hay menos de 180 pasos de
producto y conversión por hoja (se acota cada paso
por $16u$). La acumulación binaria y el cálculo de
$S$ usan menos de 50 redondeos por camino. Componer
estos presupuestos, usando la multiplicatividad del
módulo y la desigualdad triangular entre hojas, deja
la cota $2^{-97} S$ por componente. Las entradas
tienen módulos entre $2^{-64}$ y $2^{64}$; los
productos de módulos quedan en el rango normal
binary128, y el error absoluto subnormal de una
componente cancelada queda por debajo de ese
presupuesto. No se usa un error relativo de la suma
casi cancelada como si fuera el error de las hojas.

La simetría derecha reduce la cuadrícula a 675
muestras sin parejas coincidentes. En cada pareja,
una fila sin su diagonal tiene exactamente los
nodos necesarios para fijar el polinomio de grado
a lo sumo $n-2$. El modo de Fourier $n-1$, que
debe ser cero, da la diagonal. Se compone esa
regla con la DFT de bolas como una matriz fija.
Un control con polinomio disperso complejo
recupera las 2 025 entradas exactas sin usar
comparaciones en coma flotante para cerrar radios.

## Reducir el núcleo de Cauchy a recintos semilla

Para el núcleo $K_{mnpq}$ se conserva la identidad exacta

    K_(m+1,n,p,q) − K_(m,n+1,p,q) = Gram_A(m,p) · Gram_C(n,q).

Se obtiene multiplicando por $a-c$ antes de integrar; las
entradas implicadas son absolutamente integrables. La reflexión
$z\mapsto-z$ anula las entradas de suma par de grados.
Así las 2 700 entradas se recuperan de 337 semillas
(más los dos Gram) en vez de calcular cada una mediante
un recinto de borde independiente. El banco Gram comparte
los períodos entre las entradas: radios máximos observados
$1.92\cdot10^{-18}$ para A y $8.83\cdot10^{-16}$ para C.

La cuadratura de borde agrupa ahora por grado derecho p
y grado izquierdo m de A. Cada grupo comparte la proyección
de A, las primitivas y los atlas; varían los grados n y q de C.
En cada nodo, los términos son sumas de productos exteriores.
En los rectángulos de cobertura se acotan esos factores
por separado y todos se mantienen holomorfos en el
dominio requerido por la cota de Clenshaw–Curtis. No se
deduce un error de la diferencia entre mallas. Al convertir
Chebyshev para acelerar la evaluación, las incertidumbres
se mantienen en la base original y sólo se convierten
los centros. Dos semillas de control solapan con la
cuadratura en bolas evaluada entrada por entrada.

Para la contracción, el programa admite tanto propagación
directa de bolas como una expansión centrada: la derivada
de los factores de Cauchy/Gram repetidos se agrupa antes
de inflar por su error; las contribuciones de grado dos
o mayor se acotan por un producto de matrices positivas.
Estos son pasos de certificación en una fibra separada,
no una integral sobre toda la modulación de ramas.

## Continuidad en ramas complejas separadas

Este control explica cómo interpretar un recinto no nulo
de la fibra: la **función de ramas** no se anula en un
entorno complejo, aunque eso no prueba que su integral
no se cancele. Para verlo, alrededor de cada rama real
$b_j$ se escoge un disco disjunto y una función suave
$\chi_j$ igual a uno cerca de su centro. Si $b'_j$ está
suficientemente cerca, el cambio de variable común a los
seis ordinarios

    z ↦ z + Σ_j χ_j(z)(b'_j−b_j)

es biyectivo, es la identidad en infinito, lleva $b_j$ a
$b'_j$ y es uniformemente bi-Lipschitz. Por tanto compara
todos los factores de distancias, incluidos los dos
denominadores cruzados, y los jacobianos permanecen
uniformemente acotados.

El mayorante para una pareja cruzada cerca de una rama
es proporcional a
$|a-b_j|^{-1}|c-b_j|^{-5/3}|a-c|^{-1}$.
En la colisión triple de esa pareja la potencia total
$11/3$ es menor que la dimensión real 4; las colisiones
binarias tienen potencia menor que 2. El axial
$|z-b_j|^{-5/3}$ también es integrable. En infinito,
los numeradores de grados ya probados dejan
$O(|a|^{-3})$, $O(|c|^{-3})$ y $O(|z|^{-4})$
antes de los denominadores cruzados. Si los dos ordinarios
de una pareja son grandes y próximos, sus radios son
comparables y $|a-c|^{-1}$ es integrable localmente.
Las dos parejas son disjuntas, por lo que estos mayorantes
se multiplican. En un entorno compacto de ramas
separadas los coeficientes de los numeradores se acotan
uniformemente. La convergencia dominada entonces da
continuidad de la fibra normalizada en las ramas.

## Una tercera C comparte la máscara de las axiales

Con la picture −1 escalar en C₁, su carga inicial y la
de cualquiera de las axiales tienen el mismo momento
derecho y el mismo $H_j-q_\phi$ que ve una PCO.
Por eso cada F da la **misma** potencia entera para C₁,
C₃, C₄. La orientación y el signo de PCO dan
$(-1)^e$ por cada F, cuyo producto es $(-1)^8=+1$.
Los dos factores con A cancelan las dos potencias
externas −1 y aportan también producto positivo.
El resto de pares de C₁ da exponente cero. Todo esto
se verifica sobre las opciones locales antes de
imponer conservación.

La dependencia por máscara es entonces
$v_S(C_1)v_S(C_3)v_S(C_4)$, multiplicada por una
función de los otros tres argumentos. Junto con
la simetría escalar C₁↔C₂ del bloque completo, esto
implica simetría de las **cuatro** C en el
numerador derecho normalizado. No obliga a que
cada grupo de máscara sea por sí solo un polinomio
en C₂: los polos de grupos distintos podrían cancelarse.

Para interpolar no hace falta volver a evaluar
C₁. Se elige un solo nodo (sin ramas), se divide
$v_S(C_1)$ en cada grupo y se reponen los tres
factores como polinomios. Los nueve nodos
restantes de C₂ fijan el polinomio completo por
el modo de Fourier que falta. Las muestras
de A siguen siendo las 15 parejas distintas.
Así la malla se reduce de 675 a **135** nodos,
sin estimar residuos ni cambiar el núcleo físico.

## Resultado certificado: cuatro y seis ordinarios

En la misma fibra de ramas reales fijadas, con las
normalizaciones de este cálculo, los resultados son:

| Posiciones integradas | Centro redondeado | Radio válido por componente |
|---|---|---:|
| Cuatro, con C₃=−1.30 y C₄=−1.60 fijas | −0.07655414620960 − 0.05497111290708 i | 2.25×10⁻¹¹ |
| Las seis ordinarias | 80.9984213907 + 46.7644603939 i | 2.07×10⁻⁷ |

Cada recinto excluye cero. El segundo es la integral
de **todos los ordinarios**, no la de todos los moduli
de ramas. Por continuidad se mantiene no nulo en un
entorno complejo de esta curva separada; no se excluye
cancelación al integrar sobre las ramas.

La [prueba de reflexión](OPUS-B46-SU9-ESTRELLA-F19-REFLEXION-G5.md)
establece además la fase exacta $\exp(i\pi/6)$ para esta
fibra. Una malla independiente de 135 nodos para el
derecho solapa el recinto de seis y reduce el radio a
menos de $1.54\cdot10^{-7}$ por componente.

### Productos y controles

* Izquierdo: 1 808 fibras independientes de cuatro
  posiciones, cada una con malla axial 9×9 y simetría
  conjugada; se encierran las 291 600 entradas, con
  máximo radio de coeficiente 4.106×10⁻²⁷. Las 4 138
  entradas prohibidas por los OPE contienen cero y se
  fijan a cero exactamente. Las 3 600 entradas de la
  restricción axial solapan el cálculo independiente
  de cuatro ordinarios.
* Derecho: malla binary128 de 675 nodos, con radio
  máximo de muestra 5.86×10⁻⁴⁰ después de normalizar.
  Se encierran las 164 025 entradas del tensor (radio
  máximo 3.206×10⁻²⁹); las 2 025 de su restricción axial
  solapan el cálculo separado de cuatro posiciones.
  El corte de una pareja da los 45 coeficientes compatibles
  con el certificado previo. La reconstrucción alterna
  a partir de 135 de los mismos nodos solapa las 164 025
  bolas, con radio máximo 1.900×10⁻²⁹.
* Núcleo: 337 semillas comunes bastan para las 2 700
  entradas con 1 350 ceros exactos; radio máximo 0.01966
  para entradas que alcanzan 5.3×10¹⁷ en magnitud.
  Junto al corte físico de una pareja, el banco reproduce
  0.00017558605361 − 0.00042082953809 i y su recinto
  solapa el que se había obtenido por contracción directa.
* En las seis posiciones la contracción directa de bolas
  ya excluye cero por la componente imaginaria. Agrupar
  las dos derivadas de Cauchy y las dos de Gram reduce
  el presupuesto de primer orden del núcleo a 1.070×10⁻⁷;
  la cota para términos mixtos de grado ≥2 en el núcleo
  es 7.247×10⁻¹³. Se suman además los errores de los dos
  bloques, sin cancelar radios. Los números de la tabla
  usan la contracción agrupada.

Las semillas exactas de intervalo se guardan en
`../data/opus_b46_su9_g5_cauchy_seed_p*.jsonl`.
Los extremos diádicos finales están en
`../data/opus_b46_su9_g5_ordinary_joint_fibre_ball.json`.

### Reproducción abreviada

Desde `agents/dot/scripts` y con el pin físico en
`PYTHONPATH`:

```sh
cat ../data/opus_b46_su9_g5_cauchy_seed_p*.jsonl > Kseeds.jsonl
python opus_b46_su9_neutral_g5_cauchy_batch_ball.py --seeds Kseeds.jsonl --out K.json
python opus_b46_su9_neutral_g5_left_four_ball.py --save L4.json
python opus_b46_su9_neutral_g5_left_six_ball.py --samples Lnodes.jsonl.gz --out L6.json.gz --left-four L4.json
python opus_b46_su9_neutral_g5_right_profiles.py --masked --spectator --save Rnodes.json.gz
python opus_b46_su9_neutral_g5_right_spectator_ball.py --samples Rnodes.json.gz --save R6.json.gz
python opus_b46_su9_neutral_g5_joint_ball.py --left L6.json.gz --right R6.json.gz --kernel K.json --derivative
```

El certificado numérico de referencia usó la malla de
675 nodos para el derecho. El camino de 135 nodos es una
reconstrucción distinta con las mismas cargas y cotas;
puede producir radios ligeramente diferentes.
