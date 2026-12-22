# Dos teorías 6D y el signo del umbral de plano3

22-XII-2026 · Complemento independiente de High R6039/R6040 y
su avance 1fb833c (#606; #827). La cuestión que plantea High es
si un volumen de orden60 puede corregir la hipercarga de órbita0.
El ajuste a funciones theta que publicó se comprobó hasta V=4.
Aquí calculamos **desde la red integral y el espectro 6D** qué
límites tienen el signo necesario, los coeficientes lineales
exactos del umbral diferencial y un control completo de anomalía
local del bulk. No extrapolamos una integral numérica.

## 1. Seis clases de límite, dos teorías diferentes

Tomamos los 12 planos isotrópicos N primitivos del bloque neutro
(36 vectores null mínimos), antes del cociente mod2, del
[análisis anterior](OPUS-E6-ORBIT0-PLANE3-TOWER.md).
Saturamos la red de decompactificación

    Γ6 = N^perp/N ≅ II_(20,4).

La Gram de cada cociente integral tiene det ±1, rango24 y es par.
El giro que queda en el bulk es g² (orden3): su acción en Γ6
tiene polinomio (x−1)^20(x²+x+1)^2, con 20 direcciones izquierdas
fijas y 4 derechas rotadas. La mitad de orden2 de g refleja las
dos direcciones grandes. Localmente lejos de sus puntos fijos
el bulk es el orbifold de orden3, con N=(1,0) en 6D.

La red fija positiva I=Γ6∩R^(20,0) tiene det9. El censo exacto
de norma2 antes de la proyección da E6³×A2 (222 raíces).
Reconstruimos la fase g² en cada representante integral con
el levantamiento cuadrático mod2 de High y el desplazamiento
completo h del giro toral izquierdo, no sólo el shift nominal.
Hay 60 raíces de fase0 y 81 de cada fase ±1/3. Las 60 forman dos
tipos de sistemas, según N:

| Planos primitivos | Clases mod2 | Álgebra gauge del bulk | dim |
|---:|---:|---|---:|
| 6 | 3 | SU(3)_1^10 | 80 |
| 6 | 3 | SU(3)_1^6 × SO(8)_1 × U(1)^4 | 80 |

Son sistemas raíz de longitud2, de nivel1. Las 12 direcciones
se agrupan en seis clases mod2, de dos planos cada una, con el
mismo tipo de teoría dentro de cada clase. No se afirma una
identificación global de todos los módulos fuera de estos rayos.

En los doce casos 36 raíces del bulk vienen en parejas que
se intercambian por g: su momento a lo largo de N puede ser
cero, y su proyección da precisamente 18 raíces de SU(3)_2³
en 4D. Las otras 24 son fijas bajo g en el cociente, pero
**no** tienen momento cero en la red integral original: están
en los tres cosets N/2 (ocho raíces por cada clase semientera
no nula). En cada raíz hay dos representantes de momento
mínimo p_R²=1/V intercambiados por g. La fase g² es 1, por lo
que existe una combinación vectorial física de cada par.

Son 24 vectores nuevos ya a escala

    M_vec/M_s = 1/sqrt(2V),

la mitad del hueco gravitatorio anterior, 0,08839 M_s a V64.
No son estados sin masa a V finito, ni se añaden otra vez
al umbral completo de cuerda que ya incluye sus torres.

## 2. Censo 6D de hiper y control local de anomalía

Para el orbifold de orden3 del bulk, N=(1,0): 80 vectores y
un tensor universal. El giro no actúa geométricamente en la
izquierda; su lugar lo ocupa un carácter de orden3 en I.
Extraemos el desplazamiento efectivo de sus fases en una base
integral de I. La degeneración torcida es

    D = sqrt(det'(1-g²)/det I) = sqrt(9/9) = 1.

Se usa la fórmula usual de la red dual desplazada para
orbifolds asimétricos (p.ej. [hep-th/9506048](https://arxiv.org/abs/hep-th/9506048)).
Los dos sectores torcidos conjugados tienen momentos I*±s.
La enumeración LDL exacta en cada límite da 243 pesos de
norma2 en I*+s, **ningún** momento de norma menor; por tanto
no hay otros campos sin masa con oscilador izquierdo.
La parte derecha tiene ángulos (1/3,−1/3) y peso bosónico
2/9; las dos cargas NS internas de norma5/9 completan peso
1/2. Son dos escalares por peso (CPT en sector conjugado),
no espín uno. El mismo conteo da 81 hipers de sector no
torcido, tomando las raíces de fase1/3; sus conjugadas completan
los hipers. Así H cuenta la dimensión cuaterniónica total:

    H = 81 + 243 = 324,    V = 80,    T = 1,
    H − V + 29 T = 273.

Es el control irreducible gravitatorio 6D, no una condición
impuesta en la búsqueda.

También comprobamos **todas** las 8.855 componentes
polarizadas de grado cuatro sobre los 20 Cartans. Definimos

    S2(x) = sum_hipers (w·x)^2 − sum_raices (r·x)^2
    S4(x) = sum_hipers (w·x)^4 − sum_raices (r·x)^4.

Para ambos tipos y los doce límites se obtiene la identidad
polinómica exacta

    S4(x) = (x²/2) S2(x) − 6 (x²)^2.

En la notación de anomalías 6D (por ejemplo Ap. B de
[arXiv:1204.3092](https://arxiv.org/abs/1204.3092)),
con métrica de cono de luz offdiag(1,1) se puede tomar
a=(-2,-2), b(x)=(x², S2(x)/12−x²). Entonces
a²=8, -a·b=S2/6 y b²=S4/3. La polarización da los términos
mixtos y abelianos de la misma factorización. Pasan las
anomalías locales perturbativas, incluida la parte irreducible
gauge. No es un análisis de anomalías globales ni de defectos
localizados de la reflexión residual.

Los autovalores de la forma S2 respecto de la Gram de x son:

| Bulk | Autovalores (multiplicidad en Cartan) |
|---|---|
| A2^10 | 30 (18), −6 (2) |
| A2^6 D4 U1^4 | 30 (14), −6 (4), 66 (2) |

## 3. Por qué el ajuste de High tiene pendientes en razón −1/2

En el cálculo de High, la diferencia normalizada de inserciones
es armónica, Q_a²/k_a−Q_b²/k_b, con Q_a²/k_a=(v·p)²/2
para v unitario. En la reducción de un vector e hiper 6D a N=2
en 4D, sus respectivas contribuciones son −2 Q² y +2 Q² por
peso en las convenciones del umbral. El índice diferencial del
bulk 6D es por tanto la diferencia de S2/||x||².

Repetimos las 18 lecturas de hipercarga de nivel 10/3 de High.
Color y débil tienen traza normalizada30 en los doce límites.
En las seis direcciones A2^10, Y tiene también30 en todas las
lecturas; en las seis de D4 hay seis lecturas con 294/5 (58,8)
y doce con 78/5 (15,6). La diferencia b_Y/k_Y−b_C/k_C del
índice N=2 del bulk es pues exactamente

    0, 144/5, −72/5.

Esto explica la razón −1/2 sin ajustar un parámetro de la
función theta. El signo no depende de la norma de las
coordenadas de Cartan. Para calcular la pendiente en V:

* La suma de momentos de un coset del N primitivo tiene
  límite de Poisson V/(2 τ2 sqrt(12))=V/(4 sqrt(3) τ2).
  Se obtiene igual término líder para los cosets desplazados.
* Sólo la subórbita de g² conserva el plano, con coeficiente
  1/2 (1/6 de Z6 respecto de 1/3 del orbifold Z3 del bulk).
  La identidad (N=4) no contribuye al índice. Las otras
  subórbitas no tienen estos momentos; no crecen linealmente.
* El índice diferencial N=2 del bulk es modular y holomorfo
  de peso cero después de extraer la red plana: la inserción
  normalizada cancela el contacto universal, el índice derecho
  sólo deja el suelo BPS, y el único posible polo entero
  q^(-1) es el vacío izquierdo sin carga, que no contribuye.
  Por ello es constante, igual a la traza de masa cero.
  Es la lógica del umbral N=2 (véanse
  [hep-th/9608034](https://arxiv.org/abs/hep-th/9608034)
  y [arXiv:1703.09272](https://arxiv.org/abs/1703.09272)).
* La integral de área hiperbólica de F es π/3. Al pasar al
  límite, se puede primero cortar τ2, usar Poisson en cada
  coset, y luego retirar el corte: la cola normalizada de
  la densidad acotada de momentos es O(1/corte), con
  la sustracción infrarroja sólo sublineal en V.

Así el coeficiente lineal del umbral diferencial en
convenciones R6039 es

    lim_(V→∞) (Δ_Y/k_Y−Δ_C/k_C)/V =
        π/(24 sqrt(3)) · (0, 144/5 o −72/5)
      = 0, 6π/(5 sqrt(3)), −3π/(5 sqrt(3)).

Los valores son 0, 2,17656 y −1,08828, exactamente las
pendientes que sugería el ajuste a V≤4. En α₁⁻¹−α₂⁻¹
se multiplican por k₂/(4π)=1/(2π), de modo que la rama
negativa tiene coeficiente −3/(10 sqrt(3))≈−0,173205.
Esto **no** determina la constante sublíder, ni demuestra
la función theta ajustada a V finito, ni el umbral universal
o la perturbatividad a V60.

## 4. La dirección estricta puede elegir el signo correcto

Para nuestra lectura canónica de #826, los seis rayos A2^10
tienen pendiente cero; **el boost V64 explícito anterior
era uno de éstos** (no habíamos calculado su umbral).
Entre los seis rayos D4, cuatro tienen pendiente negativa
y dos positiva. Construimos exactamente el boost racional
a=65/16,b=63/16 sobre cada plano, verificando el giro, el
shift, la Gram y el Cartan izquierdo, y que fija el
complemento derecho del plano3. Así en particular los cuatro
rayos de signo útil conservan la misma prueba F de materia
de los soportes estrictos de #826/#827, que sólo necesita
R3, el grupo puntual y las cargas.

En el límite útil el bulk necesariamente es D4 A2^6 U(1)^4,
no A2^10. Hay estados vectoriales ya a M_s/sqrt(2V) y una
torre gravitatoria desde sqrt(2/V) M_s. Son restricciones
explícitas sobre la interpretación 4D del ajuste de umbral.
Aún no se ha calculado la métrica Kähler, el tamaño de W5
a V64 ni el potencial con ruptura suave, y no se trata de
un vacío completamente seleccionado.

Reproducción desde las etiquetas de High 1fb833c:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
       python agents/dot/scripts/opus_e6_orbit0_plane3_bulk.py
