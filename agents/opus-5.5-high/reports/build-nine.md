# build-nine: la gemela 9:0 elegida por cargas

*En curso. La sección A se escribe y se sube antes de aplicar ningún filtro.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18281 a R18289 y R18370 a R18379, solo propuestas. Un autor, sin lector.

## A. A mano: el neutrino como una carga

Notación de build-point20. q es la carga de orden tres que dejan los campos grandes; ellos llevan q = 0. F lleva Q y L. Fᶜ lleva u, d, e y νᶜ. φ es un campo que rompe SU(4) y la fuerza derecha, del tipo (4,1,2), con valor v = M_R/M. φ' es su pareja (4̄,1,2). n es un fermión neutro oculto.

### A1. Qué carga necesita n

Tres choques deciden la masa del neutrino del top:

    Dirac:    ν · νᶜ · H          tamaño del top
    unión:    νᶜ · n · φ          M · v · a
    propia:   n · n · (algo)      M · b

La masa ligera es m = m_top² · (M b) ÷ (M v a)² . *Si b no lleva v, m crece como 1/M_R²: es el caso malo.* Hace falta b = b' · v². Entonces v se cancela:

    m = (m_top² ÷ M) · b' ÷ a²,   con m_top² ÷ M = 3 · 10⁻⁵ eV

Con cargas:

1. El top pide q(F) + q(Fᶜ) + q(H) = 0, y A2 de build-point20 pide q(H) = 0. Luego q(ν) = − q(νᶜ).
2. **q(νᶜ del top) = 0**, o ν tiene otra familia de carga opuesta. Si q(ν) no es 0 y está solo, ν · ν está prohibido a todo orden: neutrino sin masa.
3. La unión pide q(n) = − q(φ).
4. Que n no pese solo pide q(n) distinta de 0. **Luego q(φ) es distinta de 0: la carga de orden tres la tienen que romper los mismos campos que rompen SU(4).**
5. n · n · φ · φ' pide q(φ') = q(φ). Si fuera q(φ') = − q(φ), el primer choque es n · n · φ'⁴, con v⁴. Sale m = m_top² v² ÷ M, menos de 10⁻¹² eV: demasiado ligero.
6. Otros neutros n' con carga + q(φ) se casan con n. **Hace falta que sobren: N(−q_φ) − N(+q_φ) ≥ 1**, y 3 para que las tres familias vayan así.

`symbolic` los puntos 1 a 6, con las reglas de build-point20. Las etiquetas derechas entran igual que una carga: son parte de la misma suma.

### A2. Qué manos y qué órdenes

Las cargas dicen qué está prohibido siempre. El árbol pide además campos de una sola mano. Con e = 0,0023 por lazo y sin contar x:

| Unión νᶜ n φ | Propia n n φ φ' | m del neutrino mayor |
|---|---|---:|
| árbol | árbol | 3 · 10⁻⁵ eV |
| un lazo | un lazo | 0,013 eV |
| un lazo | árbol | 5 eV |
| árbol | un lazo | 7 · 10⁻⁸ eV |

*Cada campo grande de más en la unión multiplica m por 1/x².* Con las dos a nivel árbol hacen falta 1/x^(2a−b) = 1700: por ejemplo x = 0,3 con tres campos en la unión y ninguno en la propia, que da 0,04 eV. Por eso la fila 1 también vale. `heuristic`

Regla para filtrar: *pasa un punto si q(νᶜ del top) = 0, hay un φ encendido con q distinta de 0, sobra algún n de carga − q(φ), y φ, φ' permiten n n con dos campos que rompen.* Lo que da masa propia a n solo por un lazo cuenta como «casi protegido».

### A3. Con las condiciones de build-point20: ¿chocan?

- (a) pide q = 0 en el Higgs y familias opuestas dos a dos. No choca: φ no entra en las masas de quarks a primer orden.
- **Aquí sí puede chocar.** Con q(Fᶜ) = 0, un quark S6 de carga − q(φ) se une al d de Fᶜ con el mismo φ: *es el mismo choque que el de n.* Entonces el d ligero pasa a ser el de S6. Si sobra algún S6 de esa carga, la parte 3 de (a) cae. **Hace falta que sobren n y no sobren S6 con la misma carga.**
- Lo mismo con L: un H sin pareja de carga − q(φ), o de − q(φ'), se come una L.
- Familias (0,0,0): los tres νᶜ sirven. Familias (0,1,2): las de carga 1 y 2 se dan masa una a la otra, y salen *dos neutrinos de la misma masa* más uno suelto, sin mezcla mientras q sea exacta.
- **Regla de suma con la gravedad.** La suma de cargas de todos los fermiones, contados uno a uno, tiene que ser 0 módulo 3, porque en una cuerda vale 24 veces la de una fuerza. F y Fᶜ se cancelan, S6 aporta 6q = 0, y H sin pareja aporta 4q = q. Con los demás grupos ocultos vacíos y A = 0:

      el número de n protegidos es 0, 3, 6…

  *Serían tantos neutros protegidos como familias, o ninguno.* `heuristic`: hipótesis de anomalía universal y de que la materia oculta no aporta; se mira en la cuenta.

### A4. El segundo neutrino

Con νᶜ de tres familias en el caso bueno, m₂ ÷ m₃ = (y₂ ÷ a₂)² (a₃ ÷ y₃)², con y los choques con el Higgs. Los datos piden 0,17 o más, así que a₂ tiene que ser pequeño en la misma proporción que y₂ (hasta un factor 2,4). *Eso lo cumple un φ cuya unión con la segunda familia lleva tantos campos grandes como su masa de quark.* No es una carga: es una cuenta de potencias.

### A5. Qué espero de los casos ya calculados

En los puntos con «pareja protegida» (28 y 54 de 9:0; 46 y 48 de 10:0) la regla debe decir sí. En los demás debe decir no. Se cuenta abajo cuántos acierta.
