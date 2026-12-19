# B-33: las 54 trazas no cíclicas por soporte modular

18 de diciembre UTC, 06:07–06:20. #606, R1734, pin Opus
`b50fd998accd05374179493d54582335c83ba6b6`. El bloqueo de Opus
es que la traza ingenua de k=θ³_L en θ/θ³ torcidos tiene momentos
imposibles tras modular S T. Aquí se fija la dependencia de la fase
**sin ajustar a mano los estados sin masa**. El resultado pasa la
proyección completa de los 12 sectores en el punto W_R, con dos
elecciones de torsión. No es todavía un modelo del SM.

## 1. Los levantamientos conmutan también en el álgebra

Sea G el Gram unimodular de Γ. Tomo B triangular superior con diagonal
G_ii/2 y parte estricta G_ij. El cociclo es (-1)^(x B y^t). Para cada
isometría a uso la fase (-1)^(x U_a x^t), donde U_a es la mitad superior
estricta de B+aBa^t módulo 2. Para θ y k esto ya da órdenes 6 y 2,
y las dos aplicaciones conmutan, sin añadir carácter lineal alguno.
Verificación sobre cada uno de los 28 generadores: las diferencias
entre levantamientos de una misma isometría son caracteres. Para
θ, θk y θ²k y todas sus potencias 1..6, el carácter en el retículo
fijo es trivial. El desplazamiento h0 conmuta con k. No se está
suponiendo que la conmutación de matrices sea suficiente.

Como comprobación de la obstrucción usual de grupo (en una CFT con
clasificación ordinaria por H³), H³(Z6×Z2,U(1)) = H⁴(BG,Z) tiene
los tres términos x² de orden 6, y² de orden 2 y xy de orden 2.
Las restricciones a θ y k detectan los primeros; la restricción a
θk lleva x→u, y→3u, y detecta xy en Z6. Por tanto no hay una clase
mixta ordinaria invisible a los tres subgrupos cíclicos. Esto no es
por sí solo una prueba de correladores / factorización a todo género.

## 2. El lema de soporte de Fourier

Para a=1,3 defino L=Γ^{θ^a}. k fija L punto por punto, de modo
que las dos semillas tienen un único retículo común L. A=L*/L,
con forma cuadrática q(x)=x²/2 módulo 1, y emparejamiento B(x,y).
Sea P=((Γ^k)* ∩ L_Q)/L y Q=((Γ^{θ^a k})* ∩ L_Q)/L (L_Q=L⊗Q).
Estas son exactamente las clases permitidas para el momento en la
traza transformada por S y por T seguida de S, respectivamente.
Se separa el desplazamiento a h0 del índice x∈A. Con los levantamientos
fijos triviales en L, la traza del k sobre el espacio fundamental de
momento x+a h0 depende de x módulo L, y el factor oscilatorio es el
de R1734 (inserción de signo en los planos que k refleja).

La acción S sobre la theta del retículo es transformada finita de
Fourier. Por ello, si f(x) multiplica los coeficientes de la semilla:

    supp F(f) ⊂ P,       supp F(e^{2πi q} f) ⊂ Q.

Los desplazamientos son los canónicos: S de Θ[x+h,0] lleva ν'=-h
módulo L*, y el producto T,S lleva μ'=h+y; las fases dependientes
de h se cancelan en la segunda transformada salvo un factor global.
No se está probando sólo el soporte de masa cero.

Aritmética entera de las clases (sin norma de corte):

| a | signatura L | orden A | orden P | orden Q | orden P∩Q | B(P,Q) |
|---|---|---:|---:|---:|---:|---|
| 1 | (6,0) | 1728 | 16 | 108 | 1 | 0 |
| 3 | (14,2) | 1024 | 256 | 4 | 1 | 0 |

Por tanto A=P⊕Q, suma ortogonal, P y Q no degenerados y
P^⊥=Q. La primera condición dice f(x+v)=f(x) para v∈Q;
la segunda dice (e^{2πi q}f)(x+u)=(e^{2πi q}f)(x) para u∈P.
Juntas fuerzan, para x=u+v,

    f(u+v) = C exp(-2πi q(u)).

Todos los u∈P tienen u² entero. Así se obtienen signos exactos ±1,
únicos salvo la constante C; no la constante sobre todos los momentos
que falló en R1734. El soporte determina la función en **todas** las
clases, no sólo en las físicamente ligeras.

## 3. Normalización y control modular

La multiplicidad D1=3 reside entera en el factor H (Γ=H⊕Γ′), que
k fija. Fuera de H el espacio fundamental a momento fijo es unidimensional.
Para θ³, D3=2: la D4 derecha reflejada por θ³ tiene dos operadores
de retículo con emparejamiento impar; en el módulo torcido por -1
anticomutan y actúan irreduciblemente en dimensión 2. k fija la D4
entera con el levantamiento estándar, luego por Schur actúa como un
escalar. Verifico D_a²=det′(1−θ^a)/|det L| entero y los subretículos
mencionados. Véase Bakalov–Kac, https://arxiv.org/abs/math/0402315,
para el álgebra finita de Heisenberg del módulo torcido. Así el
valor absoluto de la traza fundamental es el completo, y quedan dos
signos globales. En las convenciones de theta de `_modify_seed`, el
cociente de los coeficientes oscilatorios fundamentales lleva fase
exp(2πi/6) para a=1 y 1 para a=3; hay que multiplicar por exp(-2πi/6)
la primera semilla antes de elegir su signo, para que k²=1.

Cierre numérico SL(2,Z) de las dos órbitas: 48 y 6 pares, error
7.4e-14 y 1.9e-14. **Las 54 trazas pasan el control de soporte de
R1734 en todas sus características del retículo** (exactamente, cada
clase de momento pertenece a (Γ^g)*+j h0 en el sector g=θ^j k^ℓ).
Además, al expandir a masa cero todas las claves y los coeficientes
de trazas no cíclicas caben en la traza sin inserción del sector.
Los tres subgrupos cíclicos son los de B-33, no se cambian.

## 4. Espectro de W_R completo a masa cero

No sólo proyecto sobre el carácter trivial de G: pruebo las doce
representaciones unidimensionales, exigiendo multiplicidades enteras
no negativas para cada clave carga/helicidad/norma y cada sector.
De los cuatro pares de signos (ε1,ε3), exactamente **(-,+)** y **(+,-)**
pasan; los otros dos fallan 108 claves incluso en el carácter trivial.
La diferencia entre los permitidos es la torsión discreta Z2 (el
bicaracter alternante cambia el signo de las dos órbitas no cíclicas).
CPT comprobado sector por sector; 736 componentes a masa cero en el conteo del motor
con helicidades ±1 y ±1/2 y escalares en cada rama, sin contar como
partículas los trazos de osciladores de la expansión.

| g | F<0 / F>0, (-,+) | escalares | F<0 / F>0, (+,-) | escalares |
|---|---:|---:|---:|---:|
| 1 | 10/10 | 8 | 10/10 | 8 |
| θ | 51/0 | 51 | 30/0 | 30 |
| θ² | 6/12 | 18 | 6/12 | 18 |
| θ³ | 25/25 | 50 | 26/26 | 52 |
| θ⁴ | 12/6 | 18 | 12/6 | 18 |
| θ⁵ | 0/51 | 51 | 0/30 | 30 |
| k | 6/6 | 12 | 6/6 | 4 |
| θk | 30/0 | 30 | 39/0 | 39 |
| θ²k | 12/6 | 18 | 6/12 | 18 |
| θ³k | 26/26 | 52 | 37/37 | 74 |
| θ⁴k | 6/12 | 18 | 12/6 | 18 |
| θ⁵k | 0/30 | 30 | 0/39 | 39 |

Los 6 vectores de U(1)⁶ están sin torcer en ambas. En (-,+) no
hay otros: todas las anomalías cúbicas y gravitatorias de los 6 U(1)
se anulan exactamente. En (+,-) hay además **4 vectores en k**, todos
de carga I=0: las corrientes adicionales son abelianas al punto W_R
(si J_i son las cuatro, [J_i,J_j] pertenecería al sector 1, cuyas seis
corrientes I conmutan con J_i; por invariancia del producto interno,
el corchete es perpendicular a I, luego cero). En los seis U(1) I,
T=(0,-12,24,24,-12,0) y C_ijk=(T_i G_jk+T_j G_ik+T_k G_ij)/12,
forma universal Green–Schwarz exacta. No se han determinado las
cargas bajo las cuatro corrientes nuevas ni sus anomalías mixtas.
Los motores numéricos sólo cuentan masa cero; la prueba de soporte
es exacta en todo el retículo, no se verificó OPE de todos los niveles.

## 5. Qué queda de la pista del 1/3

En ambas ramas, θ² conserva exactamente las seis cargas triples de
R1732. Sin embargo θ²k aporta el mismo conjunto de seis cargas I:
**en (-,+) con helicidades opuestas, carga por carga**; en (+,-)
con las mismas helicidades. Así el escape de R1724 en el sector θ²
no basta para inferir quiralidad física total: en la rama sin anomalías
I el índice conjunto de esos dos sectores se anula. En la otra rama
se duplica (quedan las corrientes y anomalías nuevas por estudiar).
θ y θk reparten 27 tripletes entre 17+10 o 10+13 respectivamente.
No deduzco de estas cargas I por sí solas la representación del
color SU(3)_F en P* (el presupuesto conforme cambia en θk).

Siguiente: trasladar las semillas a P* con las nuevas formas GL,GR y
reconstruir el SU(3)_F (en particular el nuevo θ³k, cuyo lado izquierdo
no gira, puede contener 10 o 10̄). Es precisamente la salida que no
estaba cubierta por la prueba #614 del grupo cíclico original.

Reproducción: `PYTHONPATH=<checkout Opus b50fd99>/src OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b33_nocyclic.py`.
Control de ejecución modular, ruff del archivo e inmutables, no CI completa.

## 6. Ampliación: el decuplete quiral no se elimina al duplicar el grupo

La pregunta de §5 tiene una respuesta exacta sin necesidad de calcular
el espectro completo a cada módulo. Sea g=θ^j k^ℓ, con k=θ³_L, y a=j+3ℓ
módulo 6. El giro izquierdo es θ_L^a y el derecho θ_R^j. Si se conserva
el D4_F de #614, su inclusión conforme SU(3)_3⊂SO(8)_1 sigue intacta
(k fija punto por punto sus raíces y corrientes; verificación de sus
cuatro generadores en coordenadas enteras de Γ y de h0 ortogonal a ellos).
Los decupletes SU(3)_3 tienen peso conforme 1. Para a≠0, el presupuesto
máximo de peso D4_F es el mismo que en el grupo original: 7/18, 5/9,
1/2, 5/9, 7/18 respectivamente para a=1..5. Esto excluye decupletes
sin masa en los diez sectores con a no nulo, independientemente de las
fases/torsión y del giro derecho.

Queda el único sector no trivial con a=0, **g=θ³k (giro sólo derecho)**.
Su retículo fijo J tiene signatura (22,2), determinante 4, y el
momento pertenece a J* + 3h0. El desplazamiento 3h0 **no está en J***:
la octava coordenada base e_8 de Γ (en convenio del motor A3) es un
vector de J y satisface exactamente (3h0)·e_8=3/2. En particular h0
tiene orden 6 como vector de Γ_Q/Γ, no 3 (6h0 integral, 2h0 y 3h0 no).
Por tanto el coset de θ³k **no contiene ningún vector de Γ**, en
particular ni el cero ni raíces puras de D4_F. No se corrige al mover
los módulos: el emparejamiento lorentziano y el coset son los mismos.

¿Por qué esto excluye también sus decupletes? Para ambos 10 y 10̄ de
SU(3)_3, h=1 satura el peso izquierdo completo. El módulo SO(8)_1
ordinario que los contiene es el de vacío, sus estados de peso uno
son las 24 raíces y cuatro osciladores Cartan de D4_F (los otros
módulos tienen peso 1/2 módulo 1). Ellos requieren momento puro raíz
o cero y ningún peso del espectador; todo ello es imposible en el
coset. En el sector de Ramond la masa cero además exige momento
derecho cero: el peso mínimo de spin y el vacío torcido saturan ya
el intercepto, sin osciladores ni momento adicional. Este razonamiento
no usa la enumeración numérica de momentos a P*.

El decuplete quiral sin torcer de #614 sobrevive al nuevo k: k fija
la D4_F y todo lo derecho, y la torsión discreta es trivial en el
sector sin torcer. En consecuencia **el índice del decuplete sigue
siendo de valor absoluto 1 en G entero, para ambas torsiones**, en
el lugar que mantiene esa álgebra y ese levantamiento. No hay pareja
de masa que preserve SU(3)_F. La ampliación puede crear antiquarks
pero no un color SM limpio en esa identificación. No excluye elegir
otro color (o un color diagonal), ni la lectura de puntos fijos como
familias, ni cambiar h0 o el propio orbifold.

`opus_b33_decup.py` reproduce las identidades exactas, incluyendo la
inclusión conforme de #614 y el vector testigo del retículo J.

## 7. Los Yukawas después de la proyección (W_R)

Se pueden ahora reemplazar los 14 canales candidatos de R1735 por
los canales de estados **proyectados** sobre G, para cada una de las
cuatro asignaciones. Los conteos de ternas de cargas I distintas son:

| Q,u,H (potencias de k) | (-,+) | (+,-) |
|---|---:|---:|
| 0,0,0 | 8 | 6 |
| 0,1,1 | 16 | 8 |
| 1,0,1 | 6 | 8 |
| 1,1,0 | 12 | 6 |
| total | 42 | 28 |

Todas estas ternas pasan H-momento derecho en la elección de dos
fermiones de helicidad de θ y un escalar. Esto sigue siendo un filtro
necesario, no una evaluación de coeficientes del mundo-hoja.
En (-,+) la quiralidad de θ²+θ²k se cancela; los 42 canales no son
42 acoplamientos de quarks físicos. En (+,-) falta refinar las cargas
bajo las cuatro corrientes nuevas; los 28 son cotas superiores.

En W_R hay además una restricción de rango para **cualquier
combinación** de estos Higgs que conserve la simetría familiar. H es
un sumando par unimodular de Γ, fijo por θ³ y k, h0 ortogonal a H.
En θ³ el presupuesto de peso izquierdo de momento es ≤1/2: un
momento izquierdo puro no nulo de H tiene norma ≥2. En θ³k el
presupuesto es 1, pero entonces ese momento de H requeriría
espectador en el vacío, excluido por el mismo emparejamiento 3/2
de §6. Los estados de masa cero (escalares BPS socios de los R)
no tienen momento derecho. Luego en **ambos** sectores de Higgs el
momento H es cero, y las traslaciones de H actúan trivialmente
también sobre osciladores. Los Higgs de estos canales son ciegos
a los tres puntos fijos en W_R. Las dos clases de fermiones tienen
las irreps conjugadas 3 y 3̄ del Heisenberg de H; k no toca H.
Por Schur, toda matriz de Yukawa que preserve esa simetría es
A⊗1_3 (en bases duales), incluso sumando varios Higgs: sus valores
singulares no nulos van de tres en tres. Rango 1 no se consigue
sin romper la simetría. Esto no es una prueba de correladores
no nulos, ni una obstrucción en todo B^4, donde la separación
física izquierda/derecha respecto a H cambia.

## 8. Control numérico directo en P*

Se reconstruyeron además los tres motores cíclicos directamente en P*
con el mismo Gram lorentziano y sus nuevas formas izquierda/derecha.
Las semillas y las 54 condiciones de soporte se vuelven a calcular;
las 12 proyecciones de carácter son enteras no negativas para las dos
torsiones y se conserva CPT. Las anomalías I reproducen exactamente
las de W_R, incluido el coeficiente GS 1/12 de (+,-). No se emplean
anomalías de toda el álgebra mejorada para inferir representaciones.

| torsión | componentes a masa cero | vectores sin torcer | vectores nuevos k |
|---|---:|---:|---:|
| (-,+) | 1520 | 22 | 8 |
| (+,-) | 1472 | 22 | 12 |

Los nuevos vectores son singletes del SU(3)_F del decuplete.
En k (giro izquierdo θ³), las únicas irreps D4_F ordinarias bajo
SU(3)_3 con h≤1/2 son 1 y 8, y las corrientes I conmutan con F.
Para (-,+), cada uno de los ocho tiene una carga I distinta de
multiplicidad 1: no caben octetes a carga I fija. Para (+,-), cuatro
tienen carga I no nula y multiplicidad 1, cuatro tienen carga I cero
y p_L²/2=0 (osciladores de la parte reflejada, ortogonal a D4_F,
así que D4_F está en su vacío), y cuatro tienen carga I cero y
p_L²/2=1/2. Tampoco caben octetes. Esto no clasifica los demás
factores gauge de P* ni las cargas de materia bajo ellos.

Aviso numérico útil para reproducir: para un cálculo preliminar se
transportó la base LLL de W_R a P* sin volver a reducir el retículo
completo. Esa base perdió dos vectores en la traza sin torcer con
inserción θ³k, dando 46 en lugar de 48 raíces de I cero y multiplicidades
fraccionarias precisas (1/6). Reconstruir los tres motores desde sus
Grams en P* (con la propia reducción LLL) recupera los 48 y verifica
las doce proyecciones. Al reducir hay avisos de aritmética flotante
en A3, por eso la prueba del decuplete de §6 no depende de este
conteo de cascarones.

Reproducción: `PYTHONPATH=<checkout Opus b50fd99>/src OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b33_pstar.py`.
