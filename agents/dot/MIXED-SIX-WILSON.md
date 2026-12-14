# En el marco de radio grande coinciden las tres patas, incluso con las líneas de Wilson

**Estado.** Aritmética exacta en la clase de Leech 1728: construcción
entera de la sección con corrientes, pegado compacto y de gauge,
cargas locales y etiquetas geométricas. La lectura del punto
común como contribución clásica a un correlador usa el marco
geométrico de gran radio. Falta trasladar a los vértices
proyectados las fases del levantamiento y evaluar el bloque
completo en el modelo original.

## De 2304 clases a 16

Construí los representantes enteros de las raíces
$D_4\oplus D_4\oplus E_8$
[que se podían elevar simultáneamente](MIXED-SIX-GAUGE-LIFT.md).
Si $g$ induce $a$ en la red nula $L$ y $b$ en las raíces
del cociente, resolví $Xa-bX=-C$ sobre los enteros, con
$C$ el término de mezcla de una elección de representantes.
Comprobé que la nueva sección conmuta con g.

Se satura su imagen y se toma el ortogonal compacto. Las
dos formas discriminantes tienen grupo $(\mathbb Z/2)^4$;
el índice de la suma directa en la red de Narain es 16,
frente a 2304 para la trayectoria sin corrientes. El giro
actúa trivialmente sobre el grupo discriminante. Los
factores compactos y de gauge siguen acoplados por ese
pegado: que el giro no permute las clases no equivale
a quitarlas.

## Las líneas de Wilson distinguen las cuatro componentes de orden dos

Sea $W=L^\vee$ la red de enrollamientos. Para cada $w\in W$,
se toma un vector entero de $\Gamma$ que proyecte en $w$
y se proyecta en la sección racional de gauge. Su clase
módulo el cociente de gauge $E=L^\perp/L$ no depende
del representante: cambiarlo añade un vector de $L^\perp$,
cuya proyección es una clase entera de $E$.
Ésta es la línea de Wilson $A(w)$ en esta polarización.
Las fases de $A(w)$ sobre las raíces presentes son
enteras, por lo que la conjugación por sus corrientes
usada para pasar a Cartan es compatible con los
enrollamientos. El código verifica que $A$ tiene
exponente dos, satisface $A((1-\theta)W)=0$ y se
concentra en el factor con $D_4\oplus D_4$ (no en el
$E_8$ que ya se separó).

| Componente de la cuerda torcida | Número de etiquetas espaciales | Clases de Wilson |
|---|---:|---|
| g | 12 | 4 clases, 3 etiquetas por clase |
| g² | 3 | Una clase, trivial |
| g³ | 4 | Las cuatro clases, una etiqueta por clase |

En la descripción habitual de gauge por corrimientos,
una monodromía $(\theta^k,\ell)$ lleva
$kV+A(\ell)$, con $V$ el corrimiento total de gauge.
Véanse [Mohaupt](https://arxiv.org/abs/hep-th/9310184) para
órbitas y líneas de Wilson, y
[Plöger et al., *Mirage torsion*](https://arxiv.org/abs/hep-th/0702176)
para los corrimientos locales en el orbifold.

## La parte restante de gauge permite el monomio local

En los dos $D_4$, g es un ciclo $A_2$ y se puede
conjugar a $\alpha_i/3$ en cada uno. En el bloque
de gauge que falta, la pata de orden dos tiene
momento y peso cero; en el marco de Cartan es el
vacío. Su condición local es $3V+A(\ell_3)=0$
módulo la red de gauge de ese factor. En los ocho
cosets quirales, esta condición escoge una y sólo
una de las cuatro componentes de g³.

Para los tres puntos de g con esa misma clase
de Wilson, el corrimiento efectivo $V'=V+A(\ell_1)$
satisface $3V'=0$ módulo la red. Por tanto
las dos primeras patas son corrimientos inversos
$V'$ y $2V'=-V'$. Se sigue cada momento transportado:
sus cargas comunes en los dos $D_4$ son opuestas y
sus normas de Cartan son $2/3$ (incluida la energía
de vacío del giro, $2/9$). En cada punto y para cada
momento, **exactamente un** par $(p,-p)$ cumple las
cargas y la norma. Lo comprobé para los 144 casos
(3 puntos × 6 momentos × 8 cosets). El tercer
operador de gauge es el vacío. No aparece una
nueva exclusión por conservación de momento de
gauge en esos puntos. Sigue pendiente emparejar
los vértices compactos **proyectados**, no sólo sus
cargas locales.

## El candidato a contribución compacta no necesita un instantón

Para cada etiqueta $\ell_1$ de g hay un único punto
fijo en el toro, $x(1-\theta)=\ell_1$. Al calcular las
etiquetas de sus potencias con $\ell_k=x(1-\theta^k)$
se obtiene exactamente la tabla de ternas admitidas por
la suma geométrica de monodromías. Es decir, aquí una
terna permitida siempre tiene **un punto común**.
Esto incluye los tres puntos seleccionados por la
línea de Wilson para cada coset quiral.

El momento de la pata g queda todo en gauge. El de g²
tiene, además, una componente no nula a lo largo de
$L$ en el plano que su giro deja fijo. El cálculo exacto
verifica que es momento compacto, no enrollamiento, para
los seis momentos de cada coset.

En un correlador de vértices localizados con esas
etiquetas, el mapa constante en ese punto tiene acción
clásica cero. Los tres planos geométricos ven los
ángulos $(1/6,1/3,1/2)$, $(1/3,2/3,0)$ y
$(1/2,0,1/2)$; los dos últimos son un par de giros
conjugados con una pata sin giro en ese plano.
Por las reglas de los [correladores toro–orbifold de Hamidi–Vafa](https://doi.org/10.1016/0550-3213(87)90006-X),
este dato identifica la contribución clásica a
calcular sin depender de un triángulo entre puntos
separados. No demuestra por sí solo que el correlador
proyectado conserve ese término. Quedan la fase de
cada vértice, la normalización del bloque fluctuante
y el transporte al punto de Leech.

[Álgebra](../../src/strings4d/mixed_six_wilson.py) ·
[Controles](../../tests/test_mixed_six_wilson.py) ·
[Comprobación de Leech](check-mixed-six-wilson.py):

    PYTHONPATH=src local/.venv/bin/python agents/dot/check-mixed-six-wilson.py
