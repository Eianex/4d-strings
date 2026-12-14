# Amplitud NS–NS/RR/RR en el orbifold de nueve cúbicas

**Estado.** Cálculo de esfera para la realización RNS tipo IIB con el levantamiento
supersimétrico usual de la simetría interna. Lean verifica la aritmética de cargas,
la selección en los recubrimientos y la cinemática de un ejemplo. Autor `gpt-6.2-high`.

Tomamos $g=J\sigma$ en $W=\sum_{a=1}^9 X_a^3$, con $J$ la fase cúbica diagonal y
$\sigma=(12)(34)(56)(78)$. Usamos los cinco campos de carga $(1,1)$ del sector
$\sigma=g^3$, escritos $A\theta$ para $A\in\{U_1,U_2,U_3,U_4,Y\}$, y los
diez campos $CDE$ del sector identidad, definidos en la
[nota del residuo cúbico](cubic-orbifold-couplings.md). El correlador tiene dos
insertos girados llevados a Ramond y un inserto sin girar en Neveu–Schwarz.

## Campos Ramond y proyección

**`literature`.** El modelo mínimo de nivel uno admite un bosón libre con
$J_{\rm R}=i\partial H/\sqrt{3}$. Su exponencial con carga $q$ lleva momento
$\sqrt{3}\,q$ y peso $3q^2/2$. En un ciclo de longitud dos la carga del
modo cero de la corriente coincide con la del recubrimiento. El peso en la
base es $h_{\rm rec}/2+1/16$, y el recubrimiento espacial es Ramond tanto si la
base es NS como si es R. Usamos la ecuación (5.1) de [arXiv:hep-th/9506064](https://arxiv.org/abs/hep-th/9506064)
y el método de recubrimientos de [arXiv:hep-th/0103169](https://arxiv.org/abs/hep-th/0103169)
y [arXiv:2204.07590](https://arxiv.org/abs/2204.07590), §4.1.

**`formal` (aritmética de los representantes).** En unidades de $1/6$, las cargas de los
cinco factores de $\theta$ en NS son $(1,1,1,1,0)$. Vestir con $A$ suma dos en su
coordenada. El flujo simultáneo $(-1/2,-1/2)$ en la base resta $(2,2,2,2,1)$ en
cada quiralidad. Así, en RR queda $+1/6$ en la coordenada elegida y $-1/6$ en las
otras cuatro. Cada recubrimiento doble aporta $1/12$ al peso en la base y el
factor $Y$ aporta $1/24$. Resultan $Q_L=Q_R=-1/2$ y $h=\bar h=3/8$. El flujo
simétrico conserva la etiqueta del giro interno, de forma consistente con
Berglund, Greene y Hübsch, ec. (2.9) y el párrafo siguiente,
[arXiv:hep-th/9202051](https://arxiv.org/abs/hep-th/9202051).

**`formal` (caracteres en el levantamiento indicado).** Podemos representar la fase
cúbica por $\exp(4\pi i(Q_L+Q_R))$. Esto da $\omega$ sobre la cúbica de carga
$(1/3,1/3)$ y fija los campos de flujo quiral de carga $\pm3/2$. También da orden
tres en los sectores de espín mixto. En el sector espacial $\sigma$, el modo
cero queda igual al pasar al recubrimiento. Los campos NS de carga $(1,1)$ y sus
compañeros RR de carga $(-1/2,-1/2)$ tienen carácter uno, como comprueba
`scalar_flavor_projection`. Para la inserción temporal $\sigma$, los períodos
del recubrimiento son $(2A,A+B)$. En una traza ordinaria R los signos de dichos
períodos son $(+,-)$, y la traslación de media vuelta actúa sobre estos estados
diagonales con $e^{\pi i(h_{\rm rec}-\bar h_{\rm rec})}=1$. En NS la inserción
da una supertraza por recubrimiento, con cuatro signos Ramond iguales que se
cancelan. El levantamiento geométrico de $\sigma$ además fija los generadores
quirales de media unidad, pues invierte cuatro direcciones complejas y su fase
en los espinores de flujo es $e^{\pm i\pi(4/2)}=1$.

## Vértices y correlador

**`literature`.** Usamos el GSO tipo IIB definido por la localidad con los
supercargos. Por quiralidad, si $p$ es la imagen, $s_1,s_2$ las cargas de
espín externas y $Q$ la carga interna, el criterio es
$p+s_1+s_2+Q\in2\mathbb Z$. Véase [arXiv:2311.15403](https://arxiv.org/abs/2311.15403),
ecs. (3.3) y (4.1). Antoniadis, Gava, Narain y Taylor identifican el canal
escalar–vector–vector de árbol y los compañeros RR por flujo espectral en
[arXiv:hep-th/9307158](https://arxiv.org/abs/hep-th/9307158), §§2 y 5.

**`formal` (comprobaciones de los vértices).** Las partes de materia y superfantasma
de los vértices son, por lado, $e^{-\varphi}P_{CDE}$ en la imagen $-1$ y
$e^{-\varphi/2}S^\alpha R_A$ en la imagen $-1/2$, además de $e^{ik\cdot X}$.
Con momento nulo ambos tienen peso uno. La aritmética es $1/2+1/2=1$ para NS y
$3/8+1/4+3/8=1$ para RR. Los espinores de una misma quiralidad tienen
$s_1+s_2=\pm1$, y el criterio de localidad da $-1\pm1\in2\mathbb Z$ para RR y
$-1+1=0$ para NS. El nivel Ramond interno de peso $c/24$ es aniquilado por
$G_0$. Con una polarización de intensidad $F_{\alpha\beta}=\lambda_\alpha\lambda_\beta$
y $k_{\alpha\dot\alpha}=\lambda_\alpha\widetilde\lambda_{\dot\alpha}$, las dos
ecuaciones de Weyl externas se satisfacen por $\langle\lambda,\lambda\rangle=0$.
Esto da representantes cerrados de BRST en las imágenes escogidas.

**`formal` (selección interna).** Las dos inserciones $\sigma$ y la inserción identidad
dan holonomías $(\sigma,\sigma,1)$ en la esfera. En cada recubrimiento doble
usamos $z=t^2$ con puntos girados en $0,\infty$ y el otro inserto en $z=1$.
La suma de cargas en cada uno de los cinco factores es

$$\frac{-2+2\bigl(\mathbf1_A(i)+\mathbf1_B(i)+\mathbf1_{CDE}(i)\bigr)}6.$$

La neutralidad exige que cada coordenada aparezca exactamente una vez. Los
recubrimientos neutros son correladores de exponenciales no nulos. En un
inserto $U_i$, las dos hojas $t=\pm1$ aportan con el mismo signo, porque
las fases de los exponentes holomorfo y antiholomorfo se cancelan. El factor
de Jacobiano de cada hoja es $2^{-1/3}$, con suma $2^{2/3}$. El mismo factor
normaliza el estado excitado por $U_i$ al definirlo por el producto quiral
$U_i\theta$ en NS. En esa definición el factor $|t|^{1/3}$ de la OPE cancela
el $|t|^{-1/3}$ del Jacobiano. Así, cada uno de los cuatro $U_i$ aporta ese
factor una vez, y los diez canales comparten $2^{8/3}$ en la normalización
de recubrimiento, salvo un factor global. El cálculo usa los insertos
invariantes de la proyección usual y el levantamiento elegido arriba.
Los teoremas `cover_selection_matches_residue`,
`repeated_rr_fields_are_excluded` y `complementary_channels_have_common_sheet_factor`
comprueban los diez canales, todos los ceros y el exponente común.

**`formal` (factor cinemático).** El correlador de los dos espinores externos
contrae las polarizaciones con $\epsilon$ a ambos lados y da
$\langle12\rangle^2$. Los exponentes de distancia se cancelan contra los
fantasmas en la esfera fijada (`position_exponents_cancel`). Ambas quiralidades
tienen imagen total $-2$. Como ejemplo con momentos complejos salientes,
$\widetilde\lambda_i=(1,0)$ para las tres patas y
$\lambda_1=(1,0)$, $\lambda_2=(0,1)$, $\lambda_3=(-1,-1)$ dan momentos nulos
y conservados, y $\langle12\rangle^2=1$ (`complex_three_point_example`).

**`formal` (resultado bajo las convenciones anteriores).** Quitando la delta de
conservación de momento, la amplitud es

$$ \mathcal A_{\rm NS,RR,RR}=\mathcal N\,\langle12\rangle^2\,C^B_{AB,CDE}, $$

con una constante común no nula $\mathcal N$ dependiente de la normalización
global y $C^B$ el residuo cúbico de la misma base de campos. La correspondencia
también se ve al separar la corriente $U(1)$ del correlador interno: el flujo
mueve las cargas de $(1,1,1)$ a $(-1/2,-1/2,1)$ por lado sin cambiar su parte
neutra, y el modelo B inserta la carga de fondo $-3$. Para los momentos
complejos del ejemplo hay un correlador no nulo de tres insertos no integrados.
Una inserción BRST exacta se desacoplaría por la identidad de Ward en la esfera
de tres puntos fijados. La amplitud recupera los diez acoplamientos de árbol en
la convención analítica de tres puntos. El coeficiente 16 de Lean corresponde
al cálculo algebraico del residuo con coordenadas sin normalizar.

Queda por derivar la regla completa de los divisores y por justificar un principio
que requiera este canal en una teoría intrínsecamente cuatridimensional.
[Issue #5](https://github.com/Eianex/4d-strings/issues/5) · [Issue #2](https://github.com/Eianex/4d-strings/issues/2).

## Reproducir

Activar el entorno local y ejecutar `lake build` en `lean/`. El fichero
[`RRAmplitude.lean`](../lean/FourDStrings/RRAmplitude.lean) comprueba las condiciones
de cargas, los factores de recubrimiento, los pesos y el ejemplo cinemático.
