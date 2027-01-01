# build-n30: las masas de N30 con los valores de verdad

*En curso. La sección A se escribe y se sube antes de calcular masas con los valores.* Para escribirla sí he listado qué productos existen y cuántas condiciones ponen D y F.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18370 a R18389, solo propuestas. Un autor, sin lector.

## A. A mano

φ(k) es el valor del campo k; u(k) = |φ(k)|²; e = 0,0023 es un lazo.

### A1. Cuántos tamaños quedan libres

- 30 campos complejos son 60 números reales. D y F quitan 14: diez cargas, dos de un SU(2) oculto (actúa sobre 20–21, 46–47, 550–551, 562–564, 579–580 y 608–610) y dos de F.
- De los 46 que quedan, **19 son tamaños; uno es el tamaño común.** El resto son fases. `numerical`
- Lo fijo son sumas. Las que importan:

      u52 = u557 + u608 + u610 + u696
      φ557 · φ673 = φ609 · φ696        (en tamaño; los signos se cancelan)

*19 tamaños contra unos 15 datos: ajustarlos no predice nada.* Por eso solo cuenta lo que **no** se mueve.

### A2. Qué producto hace cada masa

- **Top.** Q73 · u34 · H196 y Q99 · u34 · H170, sin ningún campo más. Un solo u, luego un solo quark pesado. *No depende de los tamaños.*
- **Charm.** Q41 · (u263 o u277) · H · φ52 · φ649 · φ673 · φ679. Es el único producto a nivel árbol, igual para los dos Higgs. Por eso iba como x⁴.
- **Bottom y tau.** Con el conjugado del Higgs, solo a un lazo: como mucho 0,0023. Hace falta 0,014. **Ningún tamaño de los campos arregla el bottom por ese camino.**

### A3. Quién puede curar qué

- El charm pide que φ52 · φ649 · φ673 · φ679 baje unas 57 veces. El 52 puede bajar: arrastra a 557, 608, 610 y 696. El 696 y el 557 dan masa a parejas de leptones, así que las fuerzas lo notan algo. El 52 no aparece en las masas de las parejas de quarks. *No veo choque.*
- El 679 también sirve, pero entra en las masas de los d y del Higgs.
- **Charm y bottom no comparten campo.** El bottom depende de otra cosa: de quién es el Higgs ligero.

### A4. El Higgs ligero

Hay cuatro Higgs (1,2,2) de carga 0: 1, 27, 95 y 684. El 196 es el 1 y el 170 es el 27. A primer orden,

    W = H95 · (φ38 · H1 + φ12 · H27)

El 95 se casa con esa suma. **Queda la otra: H_L = (φ12 · H1 − φ38 · H27) ÷ raíz(u12 + u38).** Es una mezcla de 196 y 170, y la fijan dos campos de N30. `symbolic` a ese orden. Después el 684 la alcanza con tres campos, (539 o 568) · 609 · 679: una masa del orden de M · φ³. *Para que quede ligera hay que anular eso con la masa negativa de un lazo.*

### A5. Lo que temo: el bottom tan pesado como el top

H_L tiene dos dobletes: uno da masa a los up, H_u, y otro a los down, H_d. H_u y el conjugado de H_d tienen las mismas cargas del Modelo Estándar. Su matriz de masas es

    | m² + δ     B    |
    |   B     m² − δ  |

- δ nota la ruptura de SU(2)_R. Es del orden de e · v², con v = 10⁻⁵.
- B es un término H_L · H_L. ¿Lo prohíbe la carga? **No: pedir las nueve masas sin v obliga a que H y su conjugado tengan la misma carga, 2 q(H) = 0, y eso permite B.** Es del orden de e · φⁿ.

Luego B es muchísimo mayor que δ, y el ligero es H_u y H_d a partes iguales. El mismo choque da entonces masa al top y al bottom:

    m_b = m_t = m_tau   en M_R

*Las dos salidas son 1 o menos de 0,0023, y el dato es 0,014.* `heuristic`: supone que el término B de un lazo existe con el tamaño que permite la carga.

**Si el ángulo fuera pequeño, ε = 0,014, se curarían tres cosas a la vez:** bottom, tau y V_tb, porque top y bottom usarían la misma Q. Pero ε es una razón entre B y δ, y nada la hace pequeña.

### A6. La salida que sí existe

Que el d derecho de la familia del top se cambie por su primo de (6,1,1), y que la L de esa familia se cambie por un doblete (1,2,2). Entonces el top no se entera y el bottom y el tau pesan menos. *Es lo contrario de mi filtro 4, pero solo para una familia.* N30 tiene los tres d en la misma clase: o se cambian todos o ninguno.

### A7. Qué decide la cuenta

1. Si el charm baja con los tamaños sin estropear fuerzas ni neutrinos: curado, pero elegido.
2. Si B sale permitido y mayor que δ en todos los ceros: **N30 falla por el bottom, y con él todo punto de SU(4) · SU(2) · SU(2) con nueve masas sin v y los d sin cambiar.**
