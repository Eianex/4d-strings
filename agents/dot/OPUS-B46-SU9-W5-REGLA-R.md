# SU(9)₂: regla R de momento derecho, fuentes W5 e índice de masas

19 diciembre 2026 UTC · dot · sigue #677 / #673 / #605 / #606.
Pin Opus `8a7f6b8`, entrada dot `4119577`.
[Antecedente y rama de ruptura](OPUS-B46-SU9-RUPTURA.md).

**Resultado principal.** En el marco toral derecho se obtiene
una selección de superpotencial **módulo 9** a todo orden,
a partir del plano A2 y su fase de orden tres, ligada al
centro de SU9. No se postuló como simetría fenomenológica.
Para materia 9, 84_U, anti84 y adjuntos, la regla equivale
a n_F/3+n_X≡1 (mod 3), n_C≡1 (mod 3) si no hay
singletes espectadores insertados. Esto elimina
los dos W6 pesados y la vía X-X de masa de los 10
hasta grado nueve; permite C-C en W7.

Además, en el soporte compensado de dos triángulos
del trabajo anterior, incluso si se logran anular
todas las F quinticas físicas, **no pueden ganar masa
todos los pares 5/5̄ a W5**. El Hessiano efectivo
incluyendo adjuntos (no sólo fundamental/anti84)
tiene rango máximo 6 frente al necesario 10,
después de contar las cuatro direcciones Goldstone
por orientación. Para todas las 36 asignaciones de
pesos a dos triángulos disjuntos, el techo de color
es 7. Estos son resultados sobre polinomios
gauge/MSSM y la selección física, no un cálculo
de las constantes quinticas de cuerda.
La rama SM × SU3 espectador sigue verificada
hasta W4, **W5 no está resuelto físicamente**.

**Seguimiento:** [suma completa de imágenes](OPUS-B46-SU9-MONOIDE-PERIODO.md#6-resolución-del-transporte-derecho-sumar-los-dos-órdenes).
Una elección única del par de raíces de §3 está ordenada por
planos; una imagen física contiene también el orden invertido.
Para el t quintico el cálculo posterior suma las dos contribuciones,
cancela el polo y la dependencia de posición, obtiene fases cúbicas
y una integral no nula en el ansatz de cubierta izquierda afín.
Falta justificar ese ansatz para los operadores físicos.

## 1. Marco toral derecho exacto

El marco de rango14 de #677 sólo rotaba los dos E8
izquierdos mediante intercambio, pero conservaba
los giros derechos A2 (Coxeter orden3) y D4
(Coxeter orden6). Están las seis raíces simples
derechas originales en la misma red plegada
(certificado de integridad); su Gram positivo es
A2⊕D4. Se conjuga cada Coxeter dentro de su grupo
de corrientes a la fase toral ρ/h (ρ semisuma
de raíces positivas). En D4 el representante
vectorial se comprueba explícitamente:
permutación signed de tres posiciones y giro
de signo de la cuarta, autovalores 1,ζ6,ζ6²,−1 y
conjugados en las ocho dimensiones. La elección
Spin tiene orden seis (6V_D en la red raíz).
Su cuadrado es un Coxeter natural de A2, con
orden tres también sobre los módulos pegados;
fija los momentos que son ortogonales a las
raíces que gira. Las fases restantes coinciden
con el lift cíclico estándar (potencia3 es −1
en D4 y no tiene momento fijo derecho en D4).
Para A2 se usa el representante natural de
3-ciclo en SU3. La conjugación se hace sobre
los **bosones derechos**, no sus fermiones;
el supercurrent se transforma con ella.

En coordenadas de las seis raíces simples,
la fase derecha H_R es
(1/3,1/3,1/2,5/6,1/2,1/2), con norma
positiva 11/18 y 6H_R en la red.
La fase izquierda H_L del trabajo anterior
tiene norma1. La parte lineal del nuevo θ y k
es solamente el intercambio S de E8; los
desplazamientos son (j+3e)H_L+jH_R para
g=θ^j k^e. Mantienen los H fermiónicos de
Z6-II. Hay que usar el producto Lorentziano
negativo en la fase de una raíz derecha:
φ(p_R)=−p_R·H_R (producto euclídeo).
Se verifica directamente el nuevo marco sin
hipótesis de factorizar degeneraciones.

Órbitas cíclicas: rangos20,28,20, det256,1,256;
cierres 2.39e−14,2.56e−15,2.40e−14.
Se recuperan las distribuciones antiguas de
carga izquierda y H en los seis sectores de
cada órbita. No es correcto comparar además
las dos antiguas Cartan derechas fijas de θ²k:
la conjugación rota esos operadores hacia
las corrientes, no conserva sus etiquetas.
Las 54 trazas no cíclicas tienen semillas de
dimensión256 cada una, soportes S/ST 256/1,
una solución exacta, cierres 6.03e−14 y 2.96e−15.
Quedan dos torsiones físicas con 440/612 Weyl
LH y las mismas distribuciones antiguas; para
la opción quiral se recuperan todos los sectores
del Cartan izquierdo completo14 de #677.

En la opción quiral, cada etiqueta de sector,
carga izquierda y H tiene **un único momento
derecho** en el nuevo Cartan; se retienen las
multiplicidades de osciladores de la etiqueta.
No se adivina la fase de selección de las dos
raíces semienteras de s,t. Como control, el modo
de cáscaras exactas desde el pegado de Γ(6,6)
(tras extraer los dos E8 unimodulares) encuentra
una solución por etiqueta en U,k,θ,θ⁴k y dos
en s,t. La proyección completa selecciona una
de esas dos en cada etiqueta de s,t.

## 2. Supercurrent derecho y congruencias exactas

Para los PCO con H+1 en el plano 1 o 3 (unidades
de carga conforme), sus corrientes bosónicas
son raíces con fase opuesta a v₁=1/6 o v₃=−1/2.
No basta buscar todos los vectores de norma2:
se transforma explícitamente la Cartan original
del D4 en la representación vectorial SO8.
La base de autovectores de L (la acción signed
sobre las ocho coordenadas) diagonaliza las
bivectoriales de la corriente. La eigencorriente
de fase −1/6 tiene los cinco coeficientes no
nulos; para el −1 se toman las dos combinaciones
complejas de los dos autovectores reales, ambas
con seis coeficientes no nulos. Se obtiene,
exactamente, todo el conjunto de raíces de las
fases indicadas. En coordenadas simples D4,
las cinco raíces son las cuatro simples y
menos la raíz máxima; las seis de fase 1/2
son ±(0,1,1,1), ±(1,1,0,1), ±(1,1,1,0).
Para el plano A2, se pueden tomar las tres
raíces de fase −1/3 (control de Fourier del
Coxeter en SU3; incluso suponiendo todas es
suficiente para un veto por momento).

Las diferencias entre raíces de la misma
corriente generan un subretículo cuyo Smith es
(1,3) en A2 y (1,1,1,6) en D4.
Por eso hay dos congruencias separadas
Z3 y Z6 de momento conservado, no una
única fase de θ que mezcla los dos lados.
En D4 todas las raíces del primer PCO tienen
suma de coordenadas simples 1 mod6, y las del
tercero 3 mod6. Para cada campo escalar de
carga H=(h₁,h₂,h₃) y momento derecho p_D
se define r_D = Σ_i (p_D)_i−h₁−3h₃.
Cualquier W debe dar Σ r_D=4 mod6, porque
los dos fermiones aportan +(1,1,1) a H y cada
PCO cambia una unidad de H y lleva el momento
de la corriente correspondiente. Para las
9 es r_D=1, 84_U=0, anti84_t=1, anti84_s=4,
B_t=3, A_s=0. Conserva los dos cúbicos físicos.

### 2.1 La nueva regla R2 exacta a todo orden

Hay nueve fundamentales F_i, dos triadas de
θ y una de θ⁴k. Sus cargas espectadoras S
(9 filas en un espacio de rango4) tienen cinco
relaciones lineales independientes. Su
matriz Q de momentos A2 derecho es:

    (-1/3,0), (1/3,1/3), (-1/3,0),
    (1/3,1/3), (0,-1/3), (0,-1/3),
    (0,-1/3), (1/3,1/3), (-1/3,0).

El cálculo racional muestra que ker(S^T)⊂
ker(Q^T), con dimensión5 y las cinco
igualdades exactas. Así existe una aplicación
Λ lineal de las cargas espectadoras a ese
momento derecho. Toda suma neutra de cualquier
número de las 9 tiene momento A2 cero
(incluye las seis dependencias positivas,
pero no se limita a ellas). En las 84_U,
dos anti84 y dos adjuntos los momentos A2
son literalmente cero. Se puede extender Λ
a las seis direcciones espectadoras con
una elección de coordenadas que no importa
en una suma gauge neutra; se usa el pivote
exacto de la matriz S.

Para cualquier materia se resta Λ(s) de
su p_A y se toma la fase euclídea con signo
Lorentziano φ_res=−(p_A−Λ(s))·H_A.
Se define

    R2 = 9 φ_res + 3 h₂ (mod 9).

Todos los R2 son enteros, comprobados en
las 520 componentes materia (excluidos
gauginos). Para los monomios gauge invariantes
la contribución Λ(s) suma cero. El PCO de
H₂+1 lleva fase −1/3 bajo el giro A2;
el PCO inverso la fase opuesta. Por tanto
la conservación de momento de ese plano da

    Σ φ_res + (1+Σ h₂)/3 = 0 mod1,

de donde **Σ R2=6 mod9** a cualquier orden.
No depende de asumir corrientes efectivas
arbitrarias, ni de cómo se distribuyan los PCO
(la fase total se conserva incluso en OPE).

| campo | R2 mod9 | clase de centro SU9 mod9 |
|---|---:|---:|
| F_i (9) |8|1|
| X=84_U |6|3|
| C_s,C_t (anti84) |0|6|
| A_s,B_t (adjuntos) |0|0|
| singletes espectadores |0 o 3|0|

Los singletes de R2=3 son 9 de U, 6 de t y
3 de k; los de R2=0 son 3 de U, 4 de t y
2 de k. Esto se calcula con el Cartan
completo, sin mezclar gauginos.

Sin singletes espectadores insertados, si
n_F,n_X,n_C son las multiplicidades de
fundamentales, 84_U y anti84, entonces
R2 obliga n_F+3 n_X≡3 mod9; el centro
gauge obliga n_F+3 n_X−3n_C≡0 mod9.
Por tanto **n_C≡1 mod3** y
**n_F/3+n_X≡1 mod3**. Si hay singletes
de R2=3, se sustituye n_C por
n_C−n_{S,3}. Es una selección adicional
física de los primos del proyecto (momento
de corrientes de orden3 y centro SU9);
no una derivación de D=4.

El D4 da una restricción correlacionada si
se añaden singletes. En U sus 12 singletes
tienen r_D=0; en t,k los de R2=3 tienen
r_D=1 y los de R2=0 tienen r_D=3.
Módulo 2, r_D=j+e para toda la materia,
ya exigido por grupo. Módulo 3,
Σr_D≡n_F+n_C+n_{S,3}^{t/k}≡1, y
n_F≡0 por centro. Junto con R2 se deduce
n_{S,3}^{U}≡n_{S,3}^{t/k} (mod 3).
Si no se usan tales singletes, la restricción
D4 es la misma que grupo y R2, pero para
otras ramas de VEVs es una condición nueva.


Consecuencias:
- X-X con dos 84_U externos y sin otros X
  entre VEVs requiere n_F=6 como mínimo,
  n_C=1 como mínimo. Los seis F neutros
  son suma positiva de dos circuitos
  (2θ+θ⁴k cada uno), total sector0. El
  anti84 residual tiene j=3, requiere al
  menos un adjunto. Por tanto **grado10**
  es la primera posibilidad, no W7.
- C-C con dos anti84 externos requiere al
  menos n_F=3, n_C=4 (incluye los dos
  externos), es decir **grado7**.
- F³C con adjuntos: grado4 falla grupo/H;
  grado5 puede sobrevivir, grado6 falla
  grupo, siguiente oportunidad grado7.
- X con F³ y dos anti84 (dos fuentes
  pesadas W6 del soporte anterior) falla
  exactamente la selección A2.

## 3. Las 37 fuentes W5: lo que es y no es necesario calcular

Se reconstruyen los 15 tipos del soporte de
#677 y las 520 componentes materia. Las 37
etiquetas H/gauge/sector son:
10 fuentes pesadas X_U de tipo X C A³,
18 fuentes fundamentales y 9 adjuntas/anti84.
No hay fuente de singlete espectador en W5
para este soporte. Los 27 términos ligeros
provienen del polinomio F³ C A (o F³ C B)
del apartado siguiente. Todos tienen residual
H=(-1,0,-1). Los dos PCO deben estar
en D4, uno de cada tipo. Se calculó primero
la pantalla overinclusiva de cáscaras y después
la de los **momentos físicos proyectados**.
Todos los 37 admiten tres pares de raíces
que conservan el momento. Para cada una de
las 27 fuentes ligeras hay 24 distribuciones
locales de PCO (con polos de supercurrent
h_i + p·α = −1, en piernas distintas),
**nueve** de ellas con un solo par de
raíces, no dos. Así el bloque quiral derecho
en esa elección es no nulo: la selección
no los puede eliminar ni puede haber
cancelación interna de corrientes en
esas nueve elecciones. Para las diez
pesadas se obtienen 18 o 21 distribuciones
locales. A W6 se confirma por momento actual
la salida de los dos X_U; las dos fuentes
espectadoras (k,t) sí tienen residuos locales.

Esto no da la integral de cuerda: no se afirma
ningún valor quintico ni que el W5 sea distinto
de cero después de combinar el bloque izquierdo,
los cociclos y la integración. Los diez X_U
pueden absorberse en la corrección del
compensador pesado, como se explica abajo.

## 4. Polinomio ligero efectivo W5, sin conocer constantes de integrales

Se mantiene sólo los campos con VEV en el soporte
A_s,B_t,C_s,C_t,F_i de #677; los espectadores
tienen VEV cero (no incluye nuevas ramas con
ellos). Las dos constantes cúbicas físicas
c_s,c_t son no nulas, con masa X(C_s A_s + C_t B_t)
en el sentido de la acción de la exterior tercera.
Se reabsorben razones no nulas de normalización
en las variables. En notación matricial de
formas duales (C filas) la ecuación pesada
es C_s A_3 + C B_3=0, C=C_t, con A_3,B_3
la representación exterior tercera fundamental.
Así

    C_s = C M,      M=−B_3 A_3^{-1}.

El A de #677 es invertible en la exterior
tercera, por lo que la eliminación es exacta
al orden cúbico. X=0 al orden cero.
No hay términos W4 lineales en X o C_s que
generen W5 al eliminar el par: para X fuente,
con três insertos, la única clase central
sería C+dos adjuntos, semientera en H₁,H₃;
para C_s fuente, 3F no cierra grupo (los
tres F neutros tienen sector k), y dos C+adjunto
tienen H₂ residual1 que excede los PCO.
Los W4 ligeros puros fallan análogamente.
Los W5 lineales en X (diez fuentes) corrigen
C_s en orden tres de las amplitudes de VEVs,
lo que modifica W5 ligero en W7. La corrección
a X desde F_{C_s} se incorpora por la
sustitución de arriba en W5 (regla de cadena).
Por tanto el W5 efectivo líder es el W5
ligero evaluado con C_s=C M, no el Hessiano
bruto que trata las dos 84 como independientes.

Por centro y grupo, el único W5 de materia
ligera con VEVs de estas especies es 3F+C
más un adjunto: 3F es un circuito de los
seis triángulos neutros T. El t debe
acompañarse de A_s, el s de B_t.
Cualquier invariante de SU9 de ese tipo es
combinación lineal de las tres contracciones

    C(F₁ ∧ F₂ ∧ A F₃), etc.

(uno de los tres F recibe el adjunto;
acción en C equivale por Leibniz).
Por tanto hay 6·2·3=36 coeficientes posibles,
tomados aquí como **arbitrarios**: amplía el
espacio físico de coeficientes, no supone que
los integrales sean independientes ni no nulos.
La forma efectiva es
C(F∧F∧AF) o C M(F∧F∧BF), respectivamente.
El filtro gauge/H y las fuentes de ámbito
espectador valen para toda la familia de
polinomios, no para una sola contracción.

Para las dos ternas de #677 (0,3,6) y (1,5,8)
y los VEVs en posiciones (5,6,7),(5,6,8),
se escalan variables no nulas de modo que
C_t=C_(567)=1 y C_s=C_(568)=1
(B=26 veces el camino de §4 de #677).
Es una normalización algebraica: se puede
deshacer por escalas de los F de cada circuito,
C, A,B y de los coeficientes W5 correspondientes.
No exige que las normalizaciones de cuerda
c_s,c_t coincidan. Las condiciones lineales F de
C,F tienen rango10; añadiendo derivadas en
las 17 direcciones singlete SM por adjunto
(incluye derivada de M, no se lo congela)
el rango es **13**, núcleo dimensión23.
No hay F espectadores adicionales W5 en
este soporte. Se calcularon las 13 ecuaciones
en RREF: por ejemplo los tres coeficientes
t del triángulo (0,3,6) deben ser cero
individualmente, y el coeficiente s con
inserción en su tercera pierna también.
Si alguno de esos valores físicos no es cero,
este soporte líder no extiende F plano en
este espacio de campos. Cambiar soporte
o incluir singletes adicionales sigue abierto.

## 5. Masa 5: obstrucción incluso si se cumplen las F de W5

Primero, submatriz efectiva 9 F ×6 anti84
por componente visible. Para el soporte citado,
sobre el núcleo de F de rango10 ya desaparece
toda la columna anti84 con las dos posiciones
ocultas (7,8). Hay dos filas potencialmente
no nulas antes de F; ambas son combinaciones
racionales explícitas de filas F. Por ejemplo
para color, la fila de F₀ es (26/7) veces una
F_C y la de F₅ combina −18/7 y −26/7
veces dos F. El rango de esta submatriz
puede alcanzar cinco, nunca seis. **Esto
no basta para inferir masa física**, porque
los adjuntos también tienen 5/5̄.

Se calcula entonces el Hessiano completo
efectivo en un componente color y uno
débil, incluyendo los dos adjuntos. Filas:
9 fundamentales +4+4 adjuntos (17).
Columnas: 6 anti84 +4+4 adjuntos (14).
Cada una de las 36 contracciones se
deriva analíticamente dos veces
(se incluye la dependencia de M).
Por ejemplo, de C_s A₃+C B₃=0 se obtiene
δC_s=−(δC B₃+C δB₃+C_s δA₃)A₃⁻¹,
y la segunda derivada análogamente.
Se construyen las cuatro tangentes de
gauge rotas e_{i,j} con i visible,j oculto,
por orientación; ambos núcleos del
Hessiano contienen exactamente estas
cuatro direcciones para cualquier
coeficiente en el núcleo de F.
Se precisaría rango10 para que no
quedase ningún otro par vectorial
(los tres netos son irreducibles).

El espacio de Hessianos tiene núcleos
comunes de dimensión10 a la izquierda y7
a la derecha. Comprimiendo las filas y columnas
al cociente de dimensión7 común, las siete
filas tienen vecinos de columnas (base
reproducible, índices cero):

    [0,2,3], [4], [1,4,5], [1,4],
    [1,4,5], [2], [0,2,3,6].

Las cuatro filas 1,2,3,4 sólo ven tres
columnas (1,4,5), prueba de Hall:
rango máximo6 para **toda** elección de
coeficientes permitida por F.
Hay testigo racional de rango6 en el
núcleo, por lo que la cota es exacta para
el polinomio efectivo genérico. Se verifica
en color y débil y para otra razón de
amplitudes (camino 13, C_s/C_t=1/2).
En esta rama al menos **cuatro pares
de tripletes y cuatro pares de dobletes**
siguen sin masa al nivel W5 tras sustraer
las direcciones Goldstone. No deben
confundirse con cuatro multipletes SU5
degenerados, ya que el grupo está roto.

Se recorren también las 36 asignaciones
de los tres pesos de cada una de las dos
ternas disjuntas a sus tres familias.
La simetría del hipergrafo de seis
circuitos, que conserva los sectores,
tiene orden12 y es transitiva en los
12 pares disjuntos ordenados (no se
afirma equivalencia de sus amplitudes
físicas). Cada una de esas asignaciones
tiene techo de rango color a lo sumo7
en la clase de polinomios; seis casos
con techo7 alcanzan7. Por tanto ninguno
de estos soportes de pesos cierra todas
las masas W5 incluso con parámetros
libres compatibles con F. No es un
no-go de otras orientaciones, adjuntos,
circuitos o VEVs. Una rotación racional
ortogonal no trivial de ambas ternas
(conserva D) aumenta el rango de F a24,
y el techo de masa a W5 se reduce a3
en color y débil, con testigo de rango3.

## 6. Masa 10: primera oportunidad W7, no confundida con masa real

Para cada componente u,Q,e del par 10/10̄
se enumeran las sumas de 1 a5 insertos del
soporte (W3 a W7) con cargas, sectores y H.
La matriz bruta es 6×9: cuatro filas X,
dos filas anti84; una columna X y ocho
columnas anti84. En estas cargas no hay
adicionales adjuntos ni 9 que mezclar.
Hasta W6 las únicas entradas son X-C y
C-X; por tanto rango≤4+1=5, dejando uno
de los pares 10/10̄ además del índice3.
La derivación general por R2 y centro
de §2 refuerza el cálculo.

W7: tres aristas X-X y ocho C-C por
cada componente en la pantalla anterior.
Con los momentos derechos físicos, las
tres X-X quedan excluidas (R2: dos PCO
A2 de la misma fase y ningún momento
A2 neto; no se puede sumar cero).
Las ocho C-C admiten momento y residuos
locales. Se construye además el espacio
de **polinomios gauge invariantes**
para 3 F y 4 C (tres de una especie,
uno de la otra). Todas las contracciones
son tres deltas (contracción interior
de cada F en una de las cuatro 3-formas)
y la cuña de las nueve entradas restantes
con epsilon. Se recorren las 4³
asignaciones, se descartan las
antisimetrias cero y se sustituye el
compensador C_s=C M. En las tres
clases u,Q,e hay Hessianos efectivos
no nulos en los tres componentes de
anti84 ocultos 6,7,8, con ejemplos
racionales (para u: −13/3, −19/7, −13/3);
la posición5 no aparece en esta familia.
Es evidencia de que W7 ofrece una vía
gauge y local para el par 10 restante,
no una amplitud de cuerda calculada
ni un ajuste de las F a orden7.

## 7. El próximo bloque izquierdo de W5

En s, el Cartan A_s es **anti-diagonal**
en los dos E8, no el corriente gauge
diagonal. En el padre cíclico θk, el
estado derecho resuelto de A_s con
momentos izquierdos cero y un oscilador
tiene exactamente22 modos Cartan. El
proyector k podría dejar 14 (+: 8
diagonales y 6 espectadores) u 8 (−).
Se observan exactamente8, sin espectador.
Es una comprobación de la paridad de
intercambio sin adivinar una fase de torsión.

En el quintico t A_s · C_t · F₀F₃F₆
hay cuatro campos de intercambio E8
en la izquierda, con momentos de
semilla en la doble cubierta (Gram)
2,8/9,8/9,8/9 en diagonal; −2/3 entre
C_t y cada F, −1/9 entre los F,
suma cero. La cubierta de cuatro
puntos ramificados tiene género uno
(Riemann-Hurwitz). En la variable de
la corriente, el OPE con exponenciales
de semilla da polos simples del
diferencial meromorfo en puntos
ramificados (que son puntos fijos
de la involución). La proyección
anti-diagonal toma la parte impar
del diferencial bajo la involución:
los residuos en esos puntos fijos
se cancelan, dejando un diferencial
holomorfo. En género uno es una única
1-forma por el coeficiente de período.
La parte derecha tiene elección de
imagen PCO única de §3 y no se anula
por cancelación de corrientes.
Se puede avanzar además en el límite de costura
de la cubierta sin fijar una característica a mano.

Sea V la fase de vuelta en el primer E8,
p_i el momento de semilla de la pierna i,
a_i=j_i+3e_i impar. Exactamente
λ_i=p_i−a_i V∈E8. Al fusionar las piernas i,j,
el canal izquierdo no intercambia las hojas,
y cada hoja tiene desplazamiento (a_i+a_j)V/2.
Si P_++P_−=p_i+p_j, se deduce
Q=(P_+−P_−)/2∈E8−(λ_i+λ_j)/2.
Esto fija la característica del **momento de
costura**, no inventa la fase de la suma theta.
En las seis parejas de las cuatro piernas,
la enumeración LDL exacta da norma mínima Q²=1/2,
sólo dos vectores opuestos ±Q. Sus acciones
con el Cartan A elegido son no nulas, valores
absolutos 4,13/2,5/2,5/2,13/2,4.
Los operadores de fusión en la cubierta de dos
puntos ramificados (género cero) son exponentes
E8 de momento total cero, con coeficiente
local no nulo para cada uno. La corriente impar
en el cilindro ve la diferencia de hojas 2Q.
En el canal de intercambio con el lift natural,
k relaciona ambos términos de costura: la
corriente Cartan s es impar, y el producto
físico de las cinco piernas es invariante
(torsión común multiplicativa, producto uno).
Los otros cuatro campos tienen producto
impar. El carácter toral de las hojas
depende de P_++P_−, no del signo de Q,
y se cancela entre las dos costuras.
Así la proyección impar no elimina el
término líder con la corriente (ambos
momentos opuestos tienen matriz no nula).
Se ha resuelto la cáscara líder y la acción
del corriente en este canal, no el valor
de los tres coeficientes invariantes
individuales ni una integral de cuerda.

También se prueba ausencia de intercambios
sin masa en los cortes de dos piernas de
este bloque: en las seis parejas de los
cuatro twists, la norma izquierda mínima
es (p_i+p_j)^2/2 + 2Q² + (s_i+s_j)^2 = 7/3,
es decir peso h_L=7/6. Para una pareja A_s
y twist, la corriente Cartan impar tiene
modos semienteros, conserva el momento de
semilla y los exponenciales de semilla están
en su estado sin oscilador. El modo +1/2
aniquila ese estado, el primero posible −1/2
sube el peso a al menos 3/2. En esos diez
cortes no hay polo de intercambio sin masa
ni taquión. La convergencia local del bloque
en degeneraciones mejora el problema de
separar términos reducibles. Aún hay que
calcular el emparejamiento global del
theta vector de período, cociclos y la
integración: un bloque no nulo y los
residuos derechos no garantizan por sí solos
que la integral asimétrica no se cancele.
Esto conecta directamente con la línea
de períodos de Astra, sin duplicar
su modelo de E6.

## Reproducción

Pin indicado, `PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`.
- `opus_b46_su9_w5_certificate.py`: marco toral derecho,
  proyecciones y Cartan, 37/4 fuentes y masas 10,
  corrientes y reglas de momento, polinomios W7.
- `opus_b46_su9_w5_effective.py`: eliminación pesada,
  36 coeficientes, F lineales, Hessiano completo y censo
  de asignaciones. No presupone amplitudes arbitrarias
  como resultado físico, sólo un espacio mayor de prueba.

Las hipótesis conservan la geometría SU9 de #677, los
sectores de VEVs y, para las cotas de masas W5, el
soporte compensado o las variantes explicitadas.
No son una exclusión de todas las ramas SU9 ni una
derivación del número de dimensiones. No se ejecutó
CI completa local.
