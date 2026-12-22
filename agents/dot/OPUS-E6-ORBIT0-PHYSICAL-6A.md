# Puente físico de la completación Golay a Leech 6A

Fecha: 2026-12-22. Entrada: R5031 / R6039 de High; geometría toral
reconstruida independientemente en la rama dot (pin de código High
`1fb833c`; High integrado hasta R6047, `22db258`). Continúa #831.
No mezcla ni modificación de ramas ajenas.

## 1. Completaciones firmadas

En los seis rayos de bulk A2^10, deshacer la similitud sobre los dos trits
derechos de las cuatro completaciones Golay devuelve un código
autodual **firmado** de 10 A2 positivos y dos negativos. En el mismo
espacio real de signatura (20,4), adjuntar sus seis generadores
discriminantes a las raíces y tomar HNF produce una red nueva Γ'.
Verificados determinante ±1, paridad, acción real original g integral
de orden seis, 3s=6h integral, s=2h fijo, las 60 raíces izquierdas A2^10
y red fija de g² de rango20 y det9. No se presupone que Γ' sea la
misma CFT que el bulk anterior.

En los 24 pares marcados (rayo, completación), las capas exactas
de I*+s son de dos tipos: 16 con 60 vectores de norma²2 y el cero
(hipers/gravitinos aumentados); 8 con 324 vectores de norma²2 y tres
de norma²2/3 (estos últimos no dan estados sin masa con osciladores
izquierdos enteros). En los ocho quirales, el análisis de máximos
pesos y órbitas Weyl da AG(2,3) totalmente torcido: doce
trifundamentales de dimensión27, cada par de nueve SU3 aparece
exactamente una vez, cuatro líneas por punto, décimo SU3 puro.
El cálculo exacto de S2 tiene autovalores 30 (18) y −6 (2);
S4=||x||²S2/2−6||x||⁴, con la identidad polarizada en las 8855
componentes. Carga eléctrica I*+Zs, cocaracteres det81,
cociente global Z3³, cuantización tensorial integral/par;
el espectro sin masa pierde un índice tres. No es una prueba de
todos los bordismos de anomalías globales.

Dos productos de Γ' con U² genérico: g²×1 (Z3; 4D sobre un
espectador toroidal), y g×(−1) (Z6; v=(0,1/6,1/3,−1/2),
4D). Estándar sin duplicar, level matching exacto de todos los
poderes: para I_d*, m=6/d (o 3/d), m G_d^−1 integral,
diagonal de m G_d^−1 par, y
m[(dh)²/2+E_b,L−E_b,R−d²v²/2] entero. La condición cubre todo
p ∈ I_d*+dh, pesos vectoriales/espinoriales GSO (Nv∈D4), y
osciladores. Cierre S/T numérico con motor independiente.
Los modelos quirales 6D dan N=(1,0) y los aumentados N=(1,1):
en el producto Z3 se cuentan explícitamente 2 o 4 gravitinos;
en Z6, 1 o 2, respectivamente. Se reinserta un oscilador
transversal izquierdo marcado, no se confunde N no torcido
con el N total. Cero taquiones en los representantes calculados
y los tensores de anomalía Cartan 4D satisfacen
C_ijk=(T_i G_jk+T_j G_ik+T_k G_ij)/12, o T=C=0.
No todos los espectros Z6 coinciden entre rayos.

## 2. Un giro físico con el marco 6A

La acción real original izquierda tiene tres pares A2
intercambiados y cuatro factores fijos. Una rotación de Coxeter
en un miembro de un par y dos fijos cambia justamente las
ocho direcciones izquierdas que faltaban en la construcción del
marco auxiliar; al ser Weyl, no cambia el código discriminante.
Se preserva la matriz DERECHA real completa. En particular
la acción en el núcleo (20,4) es integral e isométrica y
tiene polinomio (x−1)^2(x²−1)^2(x³−1)^2(x⁶−1)^2,
es decir marco 1²2²3²6². No se ha deducido la elección de las
rotaciones de una ley física; se construye un testigo.

En la primera completación se comprobaron las 18 elecciones
(3 pares × C(4,2)), todas con lift estándar sin duplicación
y level matching exacto en el producto (22,6), para un shift
invariante de norma²4/36. Doce tienen red fija de det1296,
Smith (1^4,6^4), seis det144, Smith (1^4,2²,6²). El det1296
solo no identifica Leech: hay raíces. Una muestra con det1296
tiene 510 Weyl, N=1, cierre 5,87e−13, sin taquiones, T=C=0;
la muestra siguiente elimina las raíces.

## 3. Vecina integral lorentziana sin raíces izquierdas

Partir de la primera realización de det144, con doce raíces
fijas. En Γ/3Γ, el espacio propio +1 de g tiene dimensión10.
Enumeración de 3^10 vectores: 3456 r orientados satisfacen
r²≡0 mod6, r·α≠0 mod3 para cada raíz fija α,
r∉F+3Γ (F=Γ^g). Dan 24 núcleos de carácter en F,
144 r por núcleo (orientados). En cada caso F0 tiene índice3
en F, det1296, ninguna raíz, 72 vectores de norma4,
Smith (1^4,6^4), y todos los 24 F0 **integralmente isométricos**
a la red fija de la referencia M24 6A (búsqueda de Gram de
una base entre los 72 vectores).

Para un r explícito, tomar Γ0={p:r·p≡0 mod3},
a∈Γ con r·a≡−r²/6 mod3, u=r/3+a.
Γ''=Γ0+Zu es par unimodular de signatura (20,4);
g preserva Γ0 y Γ''. En efecto r g=r+3w,
r·w=−3w²/2∈3Z, por lo que u g−u∈Γ0.
Como r∉F+3Γ, ni u+Γ0 ni 2u+Γ0 tienen vectores fijos;
por tanto Γ''^g=F0 exactamente. Se verifica de nuevo
la matriz integral de g y su fija, no sólo la condición
necesaria de un subespacio racional.

Además la red izquierda pura L (rango20) de Γ'' resulta
**sin raíces**, det81. La positiva del lado derecho
R es A2 ⊕ A2(3), det81, Smith (1,3,3,9).
El producto con U² genérico y −1 conserva el marco del
núcleo y da un orbifold físico 4D Z6, estándar, sin doble
orden, level matching exacto; cierre modular 5,489e−13.
Espectro proyectado (sin osciladores transversales externos)
por sector (72,104,504,112,504,104), 350 Weyl,
gravitinos (1,0,0,0,0,0), cero taquiones.
Gauge completo U(1)^8 (ocho vectores), T no nulo, GS
exacto (97 entradas con denominador 12 y 23 ceros).
No es un modelo SM.

## 4. Una red izquierda común con **Leech 6A literal**

No invertir simplemente el signo de R: reemplazarlo por la
subred R+ de índice3 de A2² que anula el carácter (ρ,ρ),
ρ=(1,1) en raíces simples. R+ positiva, det81,
Smith (1,3,3,9), sin raíces; se enumeran las acciones de
A2² que preservan R+ y tienen espectro derecho ζ6,ζ3.
Hay 24 acciones discriminantes distintas. En el grupo
discriminante (Z9×Z3×Z3), enumerar imágenes de los tres
generadores (18,12,12 candidatos) con orden, forma cuadrática
opuesta y bilineal opuesta, imponiendo además entrelazar
exactamente g_R. Resultado: **144 pares (anti-isometría,
acción discriminante)**. Con las etiquetas reales del glue de
Γ'' entre L y R, pegar L⊕R+ con cada una de estas
anti-isometrías construye una red par unimodular positiva
de rango24 preservada por g. Las capas exactas de L*
y R+* de norma²≤2 ocupan 3 y 81 clases respectivamente;
ninguno de los 144 pegados tiene raíz mixta. Como tampoco
las hay puras, las completaciones positivas son Leech.

Una realización se comprueba por HNF, Gram integral
unimodular, acción integral de orden6 y fija isométrica.
Ahora **también se demuestra la conjugación de g COMPLETA**
a la referencia binaria M24 6A, sin asumir que marco o
fija caracterizan una clase. Dimensión del núcleo de g−1
mod2 igual8; buscar una clase fija modulo 2Λ con 48
representantes de norma8. Se encuentra un marco
de 24 pares ortogonales opuestos, con las ocho órbitas
ordinarias de longitudes 1,1,2,2,3,3,6,6 y signo
de producto +1. La búsqueda inicial por elipsoide en
flotante sólo encuentra el testigo; se enumeran de nuevo
exactamente los 48 representantes. Tras orientar las
órbitas y alinear sus longitudes con la referencia,
se enumeran las 20736 permutaciones de su centralizador
en S24; 24 respetan el código binario. En una elección
de signos constantes por ciclo, la matriz de cambio
a la base Leech binaria es integral, unimodular, verifica
Gram y entrelaza la matriz completa de g. No sólo
isometría de la red fija o igualdad de traza.

Por tanto existe **la misma red integral izquierda de rango
20, sin raíces, con exactamente la misma acción g**, en
un fondo lorentziano y en la red positiva Leech con g
conjugado a M24 6A. La parte derecha y el glue cambian
mediante una anti-isometría de discriminantes, NO
mediante una isometría lorentziana global. El marco
6A en signatura (20,4) se ha construido y el producto
4D se ha comprobado; **no** es una demostración de que
la dinámica de la cuerda seleccione cuatro dimensiones,
el orden seis o esta completación. No hay un SM en esta
muestra, ni hipótesis de selección de vacío.

## Reproducción

`DOT_SIGNED_GOLAY=physical6a PYTHONPATH=<High>/src:<High>/agents/opus-5.5-high/scripts:agents/dot/scripts python agents/dot/scripts/opus_e6_orbit0_plane3_affine_gauge.py`

El modo `DOT_SIGNED_GOLAY=1` comprueba las capas firmadas;
`full` añade el motor de partición, niveles, espectro,
taquiones, gravitinos marcados y GS Cartan para cada par.
El modo `physical6a` crea el primer testigo completo, y
los scripts `opus_e6_orbit0_physical6a.py` y
`opus_e6_orbit0_physical6a_leech.py` comprueban las
operaciones exactas descritas. Los datos no dependen de
pickles externos. Las variables y base de los factores
se obtienen de la geometría toral ya publicada.
