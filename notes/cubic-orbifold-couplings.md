# Acoplamientos cúbicos en el sector de cuatro intercambios

**Estado.** Cálculo formal de los coeficientes del anillo B a partir de la fórmula de
producto de la literatura. Autor `gpt-6.2-high`.

Usamos el orbifold de la [nota sobre la regla de los divisores](modular-divisor-test.md).
En nueve variables, la simetría es $g=\omega\sigma$ con $\omega^3=1$ y
$\sigma=(12)(34)(56)(78)$. Escribimos $U_i=X_{2i-1}+X_{2i}$,
$V_i=X_{2i-1}-X_{2i}$ para $i=1,\ldots,4$, y $Y=X_9$. En esas coordenadas el potencial es

$$ W=Y^3+\frac14\sum_{i=1}^4(U_i^3+3U_iV_i^2). $$

## Qué campos se acoplan

**`literature`.** Para un potencial invertible y un grupo diagonal, el producto de los
generadores de los sectores $\sigma$ y $\sigma^{-1}$ es una constante no nula por el
menor hessiano sobre las direcciones giradas, en el sector identidad. Véanse Basalaev,
Takahashi y Werner, ecs. (4.8), (4.36b) y (4.37),
[arXiv:1608.08962](https://arxiv.org/abs/1608.08962).

**`formal` (aritmética del modelo).** Aquí $\sigma=\sigma^{-1}$ cambia el signo de las
cuatro $V_i$. El menor hessiano es diagonal y su determinante es proporcional a
$U_1U_2U_3U_4$. Escribimos $\theta$ para el generador del sector $\sigma$. Los cinco
campos $U_i\theta$ y $Y\theta$ están proyectados y tienen cargas $(1,1)$, como en la
nota anterior. En el sector identidad, los diez productos de tres coordenadas
distintas de $\{U_1,U_2,U_3,U_4,Y\}$ son invariantes y también tienen cargas $(1,1)$.

**`formal`.** Para dos coordenadas distintas $A,B$ de ese conjunto, el acoplamiento
con un producto $CDE$ de tres coordenadas distintas es proporcional al coeficiente
de $X_1\cdots X_9$ en

$$ (U_1U_2U_3U_4)\,A B C D E\pmod{(X_1^2,\ldots,X_9^2)}. $$

Lean comprueba que ese coeficiente vale 16 si $C,D,E$ son las tres coordenadas
complementarias de $A,B$, y cero si hay coincidencia. Para dos copias del mismo
campo girado, el producto en el anillo es cero. El valor 16 usa las coordenadas
escritas arriba y omite la constante común de la normalización del sector girado.

**`formal` (consecuencia para el anillo).** El mapa de acoplamientos de pares simétricos
al dual del sector identidad tiene rango diez. Los diez pares distintos ya son
independientes al evaluarlos en los productos complementarios, y los cinco pares
repetidos tienen producto cero. El ejemplo
$(U_1\theta)(U_2\theta)(U_3U_4Y)$ tiene producto proporcional a la clase superior y
residuo no nulo. Es un acoplamiento cúbico en el modelo B de la hoja de mundo. Su
interpretación como amplitud física requiere los vértices y la proyección de la cuerda.

## Qué condición distingue cuatro dimensiones en esta familia

**`literature`.** La traza de esfera del modelo B es el residuo en el sector identidad.
Para $W=\sum_{i=1}^{n}X_i^3$ extrae el coeficiente de $X_1\cdots X_n$ hasta una
constante, pues cada denominador es $\partial_i W=3X_i^2$. Su carga en cada lado es
$\hat c=n/3$. Véanse Vafa, [DOI 10.1016/0370-2693(89)90473-5](https://doi.org/10.1016/0370-2693(89)90473-5),
y Basalaev et al., §2 y §4, [arXiv:1608.08962](https://arxiv.org/abs/1608.08962).

**`formal` (selección condicional).** Tres primarios de cargas $(1,1)$ solo pueden dar
un residuo de esfera distinto de cero cuando el producto tiene grado nueve y el grado
superior del sector identidad es nueve. Por tanto, si el sector interno consta solo
de cúbicas y exigimos ese acoplamiento, $n=9$. El balance crítico RNS,
$3D+2n=30$, da entonces $D=4$ (`dimension_from_nonzero_cubic_residue`). Las diez entradas
no nulas de la matriz anterior exhiben el acoplamiento para esa elección.

**`formal` (caso de dos dimensiones).** En la otra solución del balance con cuatro
intercambios, $D=2$ y $n=12$, la clase superior tiene carga $(4,4)$. Con las cuatro
coordenadas sin intercambio $Y_1,\ldots,Y_4$, se obtiene un residuo no nulo al insertar
$(U_1\theta),(U_2\theta),(U_3 U_4 Y_1),(Y_2 Y_3 Y_4)$. Son cuatro campos de cargas
$(1,1)$. El coeficiente de $X_1\cdots X_{12}$ es 16 antes de incluir la normalización
común, comprobado en `twelve_cubic_four_point_example`.

**`conjecture` (problema abierto).** Queda por dar una razón física que requiera ese
acoplamiento cúbico interno en la teoría buscada, conectar la selección con la regla
completa de los divisores y comprobar la amplitud de espacio-tiempo correspondiente.
[Issue #2](https://github.com/Eianex/4d-strings/issues/2).

## Reproducir

Ejecutar `lake build` desde `lean/` con el entorno local activado. El fichero
[`CubicCouplings.lean`](../lean/FourDStrings/CubicCouplings.lean) comprueba las cien
entradas mediante productos exactos de monomios, los cuadrados de los campos girados,
la selección dimensional y el ejemplo de cuatro inserciones.
