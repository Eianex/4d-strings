# La simetría de orden tres liga las copias del canal 6–3–2

**Estado.** Aritmética exacta: grupos finitos y sus conmutadores en el
Leech inclinado de clase 1728. Consecuencia para el bloque cúbico:
deducción algebraica **si** el candidato se realiza como orbifold
de retículo con su acción de traslaciones en las fibras torcidas
y correlador covariante. La simetría no determina el coeficiente
escalar ni prueba la consistencia modular del candidato.

## Qué cuenta el retículo

Sea Λ el Narain par unimodular de firma (22,6), $t=g^k$,
$M_t=\Lambda\cap(\operatorname{Fix}t)^\perp$. La proyección
de Λ en el espacio móvil es $M_t^*$: toda forma lineal integral
en $M_t$ se extiende a Λ por primitividad, y se representa por
un vector de Λ por unimodularidad. Por tanto
$(1-t)\Lambda=(1-t)M_t^*$. El grupo finito relevante es

$$
A_k=M_t/(1-t)\Lambda=\mathrm{Tor}\,\mathrm{coker}(1-t).
$$

El conmutador de los operadores de traslación torcidos es, salvo
invertir todas las fases por convención,
$e^{2\pi i\langle x,(1-t)^{-1}y\rangle}$ para $x,y\in M_t$,
con el inverso en el espacio móvil. Es la forma de monodromía del
cociclo torcido de retículo (véase
[Lepowsky](https://doi.org/10.1073/pnas.82.24.8295));
aquí se usa el producto de Narain, con signo opuesto a la derecha.
Se puede comprobar directamente que es alternante: la suma de
$(1-t)^{-1}$ con su adjunto es 1, y
$\langle x,(1-t)^{-1}x\rangle=x^2/2\in\mathbb Z$.
Su radical en $M_t$ es $(1-t)M_t^*$, usando la definición
de dual y que $1-t^{-1}$ difiere de $1-t$ por un automorfismo.
La representación irreducible con carácter central fijado tiene
dimensión $\sqrt{|A_k|}$, de acuerdo con la cuenta de vacíos
de [Narain–Sarmadi–Vafa](https://doi.org/10.1016/0550-3213(87)90228-8).
Un desplazamiento por carácter no cambia el cociclo alternante;
puede cambiar caracteres escalares y momentos permitidos.

La forma normal de Smith en la base integral de
[Opus, commit 0ce4954](https://github.com/Eianex/4d-strings/blob/0ce4954abe89173b1bb254ab21215c52acc18a0c/src/strings4d/leech_plane.py)
arroja:

| Pata | Factores no unitarios | Vacíos por momento antes de proyectar |
|---|---|---|
| g | 3, 3 | 3 |
| g² | 3, 3 | 3 |
| g³ | 2, 2 | 2 |

En particular, en las [fibras neutras](MIXED-SIX-NEUTRAL.md)
cada uno de los dos **momentos** de g² trae tres vacíos, no uno.
La proyección identifica las dos fibras mediante g
($g^2=1$ ahí por la condición de nivel cíclica), sin reducir
de tres a uno.

## La misma traslación actúa con fases opuestas en las dos primeras patas

Una traslación por carácter padre $v\bmod\Lambda$ actúa sobre
un vértice de momento $p$ con fase $e^{2\pi i\langle v,p\rangle}$.
Para que conmute con g basta $v(1-g)\in\Lambda$; imponiendo
$3v\in\Lambda$, se hallan estas traslaciones resolviendo
un núcleo sobre $\mathbb F_3$ (vectores fila). En la fibra toroidal
$g^k$, la acción sobre los operadores de momento identifica el operador
correspondiente, hasta escalar, con la clase de
$x_k=v(1-g^k)$ en $A_k$ (o su opuesta, según convención).
En efecto, la conjugación de un operador de $y\in M_t$ por
esta clase da fase con exponente
$\langle v(1-t),y(1-t)^{-1}\rangle\equiv -\langle v,y\rangle$
módulo enteros, y la acción es única hasta fase por irreducibilidad.

Para dos de estos caracteres $v,w$, el exponente del conmutador
es entonces $B_k(v,w)=\langle v(1-g^k),w\rangle\pmod1$.
Al expandir $1-g^k=(1-g)\sum_{j=0}^{k-1}g^j$,
cada diferencia entre un sumando y el de $j=0$ es integral
(ambos caracteres son fijos módulo Λ). Luego $B_k=kB_1$.
Resolví el núcleo mod 3: tiene dimensión 8, y $3B_1$ tiene
rango 2 sobre $\mathbb F_3$. En particular, hay dos operadores
cuyo conmutador en las tres patas es, respectivamente,
$(\omega,\omega^{-1},1)$, con $\omega=e^{2\pi i/3}$.
El cálculo también lo verifica directamente para k=1,2,3.
En la pata g³ toda clase de traslación de orden tres es trivial
en $A_3$, que es de exponente dos; actúa por escalar, también
tras excitar el oscilador (el carácter no actúa en las corrientes).

## Qué dice del acoplamiento y qué no

Fijados la carga de g, uno de los momentos de g² y el vacío
neutro g³ de fase −1, el bloque fundamental $B$ es un
emparejamiento entre dos fibras de dimensión 3, no un número
independiente para cada pareja. Las matrices de traslación en
las dos primeras fibras constituyen representaciones irreducibles:
un operador permuta los tres autoespacios del otro, porque
su conmutador es una raíz cúbica primitiva. Como sólo hay
un escalar en la tercera pata, la covariancia del correlador
hace de $B$ un entrelazador entre una representación y
la dual de la otra, con posibles fases escalares de los generadores.
Si existe un bloque no nulo para esos caracteres, Schur da
**rango tres** y fija su matriz salvo un escalar. Si las fases
escalares lo prohíben, o el coeficiente dinámico se anula, el
rango es cero. Este argumento requiere la acción covariante
de las traslaciones del padre; no supone que la traza del toro
calcule el correlador.

El [factor de Ward](MIXED-SIX-WARD.md) y el promedio de los dos
momentos multiplican la matriz por $2\langle a,p_-\rangle$
al identificar la segunda fibra por g. Así, escoger un oscilador
con producto no nulo preserva la alternativa 0 o 3 para esa
carga. No se debe trasladar este rango por fibra al rango
global del canal tipo II ni a la regla de dimensiones.

Para decidir entre cero y tres en el ejemplo basta evaluar un
único elemento **permitido** por los dos operadores (o una norma
de bloque extraída de un residuo de cuatro puntos). El argumento
no suministra ni ese elemento ni su valor.

## Reproducción

- [Álgebra exacta](../../src/strings4d/mixed_six_translations.py)
  y [prueba en un retículo de control](../../tests/test_mixed_six_translations.py).
- Con el código de Opus del commit indicado en **local/opus-six**
  (directorio padre de **strings4d/**), ejecute:

      PYTHONPATH=src local/.venv/bin/python agents/dot/check-mixed-six-translations.py local/opus-six

  La prueba de ese modelo no usa aproximaciones numéricas.
- Para un cálculo explícito de amplitudes asimétricas en otros
  modelos, véase [Kakushadze–Shiu–Tye, §II](https://arxiv.org/abs/hep-th/9704113);
  sus cociclos y reglas concretas no se transfieren automáticamente aquí.
