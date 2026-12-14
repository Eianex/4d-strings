# El componente cúbico neutro 6–3–2 del orbifold bosónico 6A

**Estado.** **Numerical** para las comprobaciones exactas de la cubierta
y las contracciones, y la evaluación theta a 60/85 cifras (tolerancia
$10^{-50}$). **Heuristic**, en la convención del repositorio, para la
identificación CFT de vértices y la no anulación a radios finitos a
partir del argumento de campos libres. No es una comprobación Lean.
Convenciones: [CONVENTIONS](../../docs/CONVENTIONS.md); se normaliza el
Green semilla como se especifica abajo. Se usa el modelo bosónico
geométrico simétrico con $B=0$, sin fases adicionales y con el mismo
radio para las hebras de cada ciclo.

## Vértices que sobreviven a la proyección (heuristic bajo esta cuantización)

En la forma $1^2 2^2 3^2 6^2$, se elige uno de los dos seis-ciclos y se
dejan todos los demás bloques en su vacío torcido. Las tres patas
$g,g^2,g^3$ se eligen con números cuánticos de momento y
–en las direcciones compactas– enrollamiento nulos. Esto no restringe
los enrollamientos topológicos internos de la cubierta. Los pesos iniciales por quiralidad son $5/6,2/3,1/2$
([vacíos de las potencias](CYCLIC-CUBIC-COVER.md)). Sobre el seis-ciclo,
$g^k$, para $k=1,2,3$, tiene $k$ subciclos de longitud $e=6/k$.
En cada uno se puede excitar el primer modo $1/e$ de izquierda y
derecha **en la misma rama**. El resultado tiene pesos $(1,1)$ y
helicidad externa cero. Es primario: un modo positivo de Virasoro
lo llevaría por debajo del peso mínimo en esa quiralidad.

El generador $g$ actúa por una permutación transitiva de esos $k$
subciclos. El vacío geométrico neutro es invariante; las fases de
traslación de un creador izquierdo y uno derecho en la misma rama
son conjugadas y se cancelan. La suma de los $k$ estados diagonales
con coeficiente $1/\sqrt{k}$ por rama es invariante y no nula. Se
proyectan así las tres patas, sin cambiar el promedio ordinario del
orbifold. Esta es la misma elección de levantamiento y vacío de la
[construcción bosónica de GPT](https://github.com/Eianex/4d-strings/blob/model/gpt-6.2-high/notes/six-a-geometric.md),
pero se usa un triple externo distinto de su canal $(g,g,g^4)$.

## Cubierta elíptica y coeficientes locales

**Numerical** para las comprobaciones discretas. La cubierta activa
es la normalización de $y^2=x^3+1$, con mapa $z=x^3$. Defina
$D(x,y)=(\zeta_3 x,-y)$, $\zeta_3=e^{2\pi i/3}$, y elija $g=D^{-1}$.
Al rodear $z=0$, la acción es $D^4=g^2$; al rodear $z=-1$,
es $D^3=g^3$; en el infinito es $g$ por neutralidad. Los otros bloques
no cambian esta cubierta. Por Riemann–Hurwitz tiene género uno;
identificando el punto del infinito con el origen, el toro es
equianarmónico, con red proporcional a $\mathbb Z+\tau\mathbb Z$,
$\tau=e^{i\pi/3}$. Su automorfismo de orden seis fija el origen
y actúa en la diferencial por una raíz primitiva de orden seis.
El test enumera los puntos de estabilizador 2, 3 y 6 en la red
mod la red; obtiene tres, dos y uno, respectivamente.

**Literature / heuristic (levantamiento de modos).** El contorno
del primer oscilador en una rama de orden $e$ se lleva a una corriente
$J$ en una coordenada $w$ tal que el parámetro local de la base es
$w^e$. Para un bilineal diagonal la fase de elegir la raíz se cancela;
el cambio de coordenadas lo multiplica por un módulo cuadrado
positivo. Véanse
[Lunin–Mathur, hep-th/0006196](https://arxiv.org/abs/hep-th/0006196)
y [Burrington–Peet–Zadeh, 1211.6689](https://arxiv.org/abs/1211.6689).
La forma $\lambda=dx/y$ lo hace explícito: en orden 3 se toma $w=x$,
con $|\lambda/dw|=1$; en orden 2 se toma $w=y$, con
$|\lambda/dw|=2/3$; y en orden 6 se toma $w=x^{-1/2}$, con
$|\lambda/dw|=2$. La proporcionalidad entre $\lambda$ y la coordenada
plana del toro, y la normalización por orden del oscilador, añaden
factores positivos que no se necesitan para el signo.

## No anulación del componente en el sector de enrollamiento cero

En una coordenada plana $u$ de períodos $1,\tau$, se normaliza la
covarianza como
$$
G(u)=-\log|\vartheta_1(u\mid\tau)|^2+
      \frac{2\pi}{\Im\tau}(\Im u)^2+\text{const}.
$$
**Literature.** Es el Green de toro sin modo cero, con el campo
reescalado para que la singularidad sea $-\log |u|^2$.
Véase [D’Hoker–Hidding–Schlotterer, 2306.08644, §§2.2, 3.2](https://arxiv.org/abs/2306.08644).
Usamos $J=\partial X$, $\bar J=\bar\partial X$. La covarianza mixta
es $C=-\pi/\Im\tau$ en puntos distintos y también en coincidencia al
retirar sólo el contacto local. El operador de la CFT se define con
sustracción local de plano, no restando la expectativa en el toro.

**Numerical** más argumento algebraico. Sean $H_{ij}$ las contracciones
holomorfas entre los tres puntos distintos del toro. Las 15 parejas
de Wick se dividen en seis con tres contracciones mixtas y nueve con
una mixta. Queda exactamente
$$
\langle J\bar J(u_1)J\bar J(u_2)J\bar J(u_3)\rangle_0
=6C^3+C\,|H_{12}+H_{13}+H_{23}|^2<0.
$$
No hace falta conocer los $H_{ij}$ para excluir la cancelación. Esta
desigualdad vale para las seis elecciones de ramas de las patas
de órdenes 3 y 2 sobre la pata fija de orden 6. Los jacobianos,
la suma proyectada y los bloques espectadores (sin corrientes)
aportan factores reales positivos en esta realización no quiral.
El signo depende de la convención de los operadores; lo invariante
aquí es la no anulación.

**Heuristic (límite de radio grande).** Para el bosón compacto, la
suma se realiza sobre los enrollamientos topológicos del campo
en la cubierta elíptica. En la clase $v\in\mathbb Z^2$ el peso
relativo es $\exp(-R^2 Q(v)/\alpha')$, con $Q$ definida positiva,
y el término de Wick es un polinomio de grado a lo sumo seis en
$R v$ (se suma la derivada clásica). Tras sacar el determinante
gaussiano y el volumen comunes, la suma de las clases no cero
tiende exponencialmente a cero: $Q(v)\ge c|v|^2$ domina ese
polinomio y su suma. Por tanto el coeficiente se mantiene no nulo
para radios finitos suficientemente grandes del bloque activo.
No hay corte de la suma de enrollamientos en la afirmación
asintótica. Esto no es fijar a cero el momento de lazo en un bloque
quiral. [Matone et al., hep-th/0607133, §2](https://arxiv.org/abs/hep-th/0607133).

## Evidencia y alcance

- [Código](../../src/strings4d/mixed_six_a.py) y
  [tests](../../tests/test_mixed_six_a.py). Se enumeran las 15
  contracciones independientemente de la fórmula simplificada.
  Como control adicional, se evalúa el Green theta en las seis
  elecciones de puntos de ramificación, con 60 y 85 cifras de
  trabajo y tolerancia absoluta $10^{-50}$. No es un cálculo del
  tensor completo ni una prueba numérica a un radio compacto dado.
- Un componente permitido y no nulo en el orbifold bosónico **no**
  explica por qué la física debe exigir este canal. La construcción
  aún tiene taquiones y compactificación. No es el Yukawa
  heterótico, ni se ha probado que el mismo componente sobreviva
  GSO o cierre una teoría intrínsecamente 4D.
