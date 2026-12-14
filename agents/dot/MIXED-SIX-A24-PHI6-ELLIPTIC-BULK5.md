# Orden 6: espectro de volumen antes de la reflexión y prueba de anomalía cúbica

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** censo exacto del fondo de árbol al abrir el
quinto radio; control de paridad y cuantización para la
parte no abeliana simple y sus términos mixtos con dos
cargas abelianas residuales. No se calculan los niveles
de cuerda ni la cuantización para la forma global del grupo.

El [canal localizado](MIXED-SIX-A24-PHI6-ELLIPTIC-CONTINUUM.md)
permite que la gravedad vea cinco dimensiones sin que tres
hipermultipletes del volumen se acoplen entre sí. Para
comprobar la consistencia de esta interpretación hay que
contar las partículas que sí viven en el volumen, no sólo
los modos 4D que dejó la reflexión. El censo da diez
hipermultipletes cargadas por el factor no abeliano y permite
separar la anomalía de la materia localizada de la posible
contribución del volumen. En la parte no abeliana pura no
aparece una obstrucción de medio entero.

## 1. Dos clases de momento quinto blando

En el plano del radio, \(a=n_+/3\) se aligera y \(b=n_-\)
se hace pesado. En el interior de la dirección grande
imponemos \(g^2\) primero y dejamos \(g^3\) como
la reflexión del intervalo. Las clases de momento
que pueden tener masa de volumen cero están en
\(k=0,2,4\). Escribimos
\[
  p=p_0+\lambda a,\qquad
  p_0\perp\operatorname{span}(a,b),\quad (p_0)_R=0.
\]
No hay componente de arrollamiento que crezca con el
radio. El [retículo saturado del plano](MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS-WARD.md)
contiene \((a+b)/2\), de producto \(-2\) con \(a\).
La proyección de \(\Gamma\) está en el dual de ese
retículo; para \(g^{-2}\) se cumple lo mismo, porque
el proyector fijo conserva el plano y el representante
del desplazamiento tiene proyección nula allí.
Así \(2\lambda\in\mathbb Z\); trasladar por \(a\)
no cambia \(p_0\). Hay que censar \(\lambda=0,1/2\),
incluidos los estados semienteros que no se cuentan
como ceros 4D. Para cada clase se resuelven las
restricciones con Smith y se agota la capa de masa
de volumen cero por una forma cuadrática positiva.

La parte de corrientes izquierdas a momento quinto
cero tiene rango 19: se toma el Cartan fijo de \(g^2\)
y se excluye la dirección izquierda del radio. En el
sector no torcido, sólo \(\lambda=0\) da candidatos
cargados: 164 raíces antes de la fase, todas fijas
linealmente por \(g^2\). De ellas, 110 tienen fase
uno y son las raíces \(A_{10}\); las 54 restantes
tienen fases conjugadas e incluyen \(\pm b_{\rm Cartan}\).
Los sectores torcidos de volumen no dan nuevos
vectores: el oscilador del vector exterior derecho
ya gasta peso \(1/2\) antes del peso de giro, o bien
un oscilador exterior izquierdo gasta 1 antes del
peso de giro izquierdo. El álgebra de calibre
de corrientes izquierdas es por tanto
\(\mathfrak{su}(11)\oplus\mathfrak u(1)^9\)
antes de imponer \(g^3\) o encender FI. No se incluye
en este rango el posible gravifotón de origen derecho
ni se fija la forma global del grupo.

## 2. Materia de volumen

Las fases no triviales de las raíces no torcidas
se emparejan con las dos fases de la componente
fermiónica interna del hipermultiplete. En la tabla
se elige una orientación 4D; la fase conjugada
aporta la otra polarización, no otro hipermultiplete.
En \(k=2\), la proyección por \(g^2\) es el
estabilizador de traslación de la propia cuerda
torcida; el nivel físico permite la polarización
de hipermultiplete. Se cuenta una helicidad y
\(k=4\) se incorpora por CPT. Cada fila de
fundamental o antifundamental contiene todos los
pesos completos de la representación.

| Sector de volumen | \(\lambda\bmod 1\) | Fundamentales | Antifundamentales | Componentes singletes contadas |
| --- | ---: | ---: | ---: | ---: |
| No torcido | 0 | 1 | 1 | 5 |
| No torcido | 1/2 | 0 | 0 | 0 |
| \(g^{-2}\) y CPT | 0 | 2 | 2 | 32 |
| \(g^{-2}\) y CPT | 1/2 | 2 | 2 | 40 |

No se incluyen todos los moduli neutros sin momento
en la primera fila. El número relevante para la
anomalía de paridad simple es **10**
hipermultipletes fundamentales o conjugadas; no
son 10 familias 4D. En la convención del factor
simple simplemente conexo, en cinco dimensiones
la cuantización del término cúbico exige
\(k_{\rm CS}+\tfrac12\sum_{\mathrm{hiper}}A(R)\in\mathbb Z\),
donde \(A(\mathrm{fund})=1\) y
\(A(\overline{\mathrm{fund}})=-1\);
cambiar la orientación de una hipermultiplete
no afecta el test módulo uno.
Véase [Intriligator, Morrison y Seiberg, arXiv:hep-th/9702198](https://arxiv.org/abs/hep-th/9702198),
§2. La parte de paridad de estos campos no fuerza
un nivel semientero. No estamos suponiendo que
los términos mixtos, ni los cocientes por el
centro, tengan la misma cuantización.

## 3. La anomalía no abeliana local admite nivel entero

En las clases localizadas alineadas por el
[canal marcado](MIXED-SIX-A24-PHI6-ELLIPTIC-PROFILE.md)
la contribución cúbica simple de la materia
reflejada es \(+1\) en la primera clase y \(-1\)
en la segunda: en \(k=1\) da \(+1,-2\)
y en \(k=3\) da \(0,+1\). La parte integrada
del volumen también es cero al efectuar su
proyección 4D; se verifica con la cuenta
quiral de \(k=0,2,4\). Los campos de
momento entero no distinguen los dos extremos
en la anomalía de baja energía. Los de
momento semientero sólo pueden contribuir
a la diferencia si \(g^3 p_0=p_0\):
de lo contrario la inserción de reflexión
tiene traza cero. Es el criterio del
[censo impar](MIXED-SIX-A24-PHI6-ELLIPTIC-ODD-FI.md).
Exactamente dos fundamentales y dos conjugadas
del sector semientero pasan ese test.

En el modelo de intervalo para cada una de
esas cuatro hipermultipletes completas, la
reflexión aporta \(A(R)/2\) con un signo
de paridad en un extremo y el opuesto en
el otro. Siguiendo la convención de
anomalías de fermiones de
[Groot Nibbelink, Nilles y Olechowski, arXiv:hep-th/0205012](https://arxiv.org/abs/hep-th/0205012),
§6, eso deja un par de la forma \((k,-k)\)
con \(k=1+\tfrac12\sum_{j=1}^4\varepsilon_j\),
\(\varepsilon_j=\pm1\), sin resolver
los signos del levantamiento en el lazo.
Por tanto todos los niveles requeridos
en este test son enteros, entre \(-1\)
y \(3\) en la orientación elegida.
No es una determinación de que el nivel
correcto esté efectivamente presente.

## 4. Dos comprobaciones mixtas de la parte residual

Usamos las cargas enteras \((x,u)\) del
[censo FI](MIXED-SIX-A24-PHI6-ELLIPTIC-CHIRAL.md);
la evaluación explícita muestra que son
enteras también en las dos clases de
momento del volumen. Para la anomalía
\(SU(11)^2 U(1)\) normalizamos por un
fundamental Weyl de carga uno, y contamos
igual la fundamental y la conjugada
a carga abeliana fija. Las dos clases
localizadas aportan \((0,10)\) y
\((0,-10)\). Las cuatro hipermultipletes
coloreadas que pueden contribuir al
armónico impar tienen cargas
\((1,1),(1,1),(1,-1),(1,-12)\).
Así los niveles de inflow requeridos
tienen clase módulo enteros
\((0,1/2)\), cualquiera que sea su paridad.
El medio entero en \(u\) no es un fallo:
la mitad de la suma de las cargas
coloreadas del volumen tiene exactamente
la misma clase. Las tres filas de volumen
aportan, antes de dividir por dos,
\((0,-11),(0,11),(4,-11)\).
Es la extensión del test de paridad al
producto mixto: la contribución
semientera de un fermión se mide por su
carga abeliana multiplicada por el índice
cuadrático. La coincidencia se comprueba
en las dos direcciones y no determina los
coeficientes enteros.

Esto es un control en la normalización del
producto simplemente conexo y las direcciones
de carga enteras indicadas. Faltan los términos
puramente abelianos, los gravitatorios, la
forma global del calibre y el cálculo de
los coeficientes reales del fondo. Tampoco
prueba la existencia del vacío FI reajustado
a radio infinito ni selecciona cuatro
dimensiones intrínsecas.

**Reproducción:** [test_mixed_six_a24_phi6_elliptic_bulk5.py](../../tests/test_mixed_six_a24_phi6_elliptic_bulk5.py).
