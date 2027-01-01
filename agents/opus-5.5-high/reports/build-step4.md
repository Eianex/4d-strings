# build-step4: el segundo escalón de las masas como cuarta potencia de S

*En curso. La sección A se escribe y se sube antes de calcular nada.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18376 a R18389 y R18430 a R18439, solo propuestas. Un autor, sin lector.

## A. A mano

E = S⁴. v = M_R ÷ M, unos 2 · 10⁻⁵. F lleva Q y L; Fᶜ lleva u, d, e y νᶜ. q es la carga que dejan los campos neutros encendidos, que llevan q = 0. q(E) = s, distinta de 0, de orden tres.

### A1. Con s distinta de 0 ya nada está prohibido para siempre

Un choque de carga −n·s necesita E a la n, con n = 0, 1 o 2. E³ es neutro. El conjugado de E da la carga contraria pero cuesta un lazo: 0,0023 · E, menos que E² si E pasa de 0,0023. Luego hay tres tamaños: **1, E y E².** `symbolic`

### A2. Qué cargas dejan un solo quark pesado

Escribo las cargas respecto a la familia del top: F_i necesita a_i potencias de E y Fᶜ_j necesita b_j, módulo 3. El choque F_i · Fᶜ_j · H sale con E a la (a_i + b_j módulo 3). El top es a = b = 0. Para que no haya otro del tamaño 1, las otras dos familias no pueden cumplir a_i + b_j = 0. Con bottom y tau a primera potencia queda **un solo caso: a = b = 1 en las dos familias ligeras.**

             Fᶜ3   Fᶜ2   Fᶜ1
    F3        1     E     E
    F2        E     E²    E²
    F1        E     E²    E²

*El charm no sale a E: sale a E².* Poner el charm a E pide a + b = 1, es decir (0,1), (1,0) o (2,2). Los dos primeros mezclan la familia 2 con la 3 a tamaño 1. En el tercero F3 · Fᶜ2 sale a E² y V_cb es del orden de uno. `symbolic`

### A3. El Higgs: por qué sin cambio de sitio no hay bottom ni tau ligeros

¿Hace falta q(H) = 0? **Ya no.** El término H · H tiene carga 2 q(H), y E lo arregla siempre. Cuesta como mucho 0,0023 · E², unas 10⁻⁷, y lo que distingue a H_u de H_d* es 0,0023 · v², unas 10⁻¹². Gana la mezcla: el Higgs ligero es mitad y mitad.

Eso es más general que E. Por debajo de la masa de la cuerda y por encima de v la fuerza derecha es exacta. Un Higgs solo, que sea su propio conjugado bajo ella, da **la misma matriz a los up, los down y los leptones**, con SU(4) también exacta. Luego:

    m_b = m_tau = m_top en M_R, si los d y las L ligeras son las de Fᶜ y F

**Ninguna carga cura esto, ni E ni otra.** `symbolic`, salvo correcciones del orden de v y suponiendo que sobrevive un solo Higgs. *Hace falta que el d y la L de la familia del top cambien de sitio, como hizo el d en N30.*

### A4. Con los dos cambios de sitio, la tabla sale casi sola

Sin el d3 quedan las columnas Fᶜ2 y Fᶜ1. Sin la L3, las filas F2 y F1. El d y la L que entran son de (6,1,1) y (1,2,2): su choque con el Higgs lleva un campo que rompe, o sea v. Con E = 0,015:

| dividido por el top | De dónde | Tamaño | Dato en M_R |
|---|---|---:|---:|
| bottom | F3 · Fᶜ2 | E = 0,015 | 0,014 |
| tau | F2 · Fᶜ3 | E = 0,015 | 0,02 |
| strange | F2 · Fᶜ1 | E² = 2 · 10⁻⁴ | 2,8 · 10⁻⁴ |
| mu | F1 · Fᶜ2 | E² = 2 · 10⁻⁴ | 1,2 · 10⁻³ |
| down | primo | v = 2 · 10⁻⁵ | 1,4 · 10⁻⁵ |
| e | primo | v = 2 · 10⁻⁵ | 6 · 10⁻⁶ |
| charm | F2 · Fᶜ2 | E² = 2 · 10⁻⁴ | 3,5 · 10⁻³ |
| up | F1 · Fᶜ1 | E² = 2 · 10⁻⁴ | 6 · 10⁻⁶ |
| V_tb, V_cb | | 1 y E = 0,015 | 1 y 0,04 |

*Seis masas y dos mezclas a un factor 6 o mejor, con dos tamaños: S y v. Fallan charm, 17 veces ligero, y up, 35 veces pesado.* `heuristic`, sin contar números de orden uno. Lo he escrito conociendo los datos: es una comprobación de tamaños, no una predicción.

*Variante.* Si q(H) = −s, el conjugado del Higgs da el cuadrado de abajo a un lazo, sin E: charm y mu a 0,0023, que es lo suyo, pero también strange y up.

### A5. La anomalía

Con a = b = 1, Σ q(F) = 3 q(F3) − 2s = s, y Σ q(Fᶜ) = s. SU(2)_L y SU(2)_R piden lo mismo y quedan iguales solas. SU(4) pide Σ q(S6) = Σ q(H sin pareja). *No choca*, y ya no obliga a que n6 sea múltiplo de 3. El caso de antes, con cargas opuestas, no admitía dos familias iguales y una distinta. `symbolic`, con anomalía universal.

### A6. Lo que puede matarla: con una sola carga de orden tres, E despierta a todos

Por A1, E da masa a todo lo que la regla dejaba ligero:

1. **Quarks nuevos:** M · E o M · E², o sea 10¹⁴ GeV o más. build-point20 vio que sin quarks nuevos ligeros las fuerzas fallan por 4,5 o más.
2. **Neutros n:** masa propia M · E² en vez de M · v². El neutrino mayor sube a

       3 · 10⁻⁵ eV · E² ÷ v² = 15 eV, con v = 2 · 10⁻⁵

3. **El cambio de sitio:** el d3 se une al quark nuevo con M · v, y ese quark tiene ya M · E². Como v es menor que E², *no cambia de sitio*. Entonces b = top.

**Una sola carga de orden tres no sirve.** `heuristic` en los números, `symbolic` en las cargas.

### A7. Lo que hace falta entonces

Dos reglas a la vez: una que E rompe y otra que E respeta. El grupo de cargas G tiene que tener s dentro y, **al quitarle s, dejar todavía una carga de orden tres**: dos de orden tres, o una de orden nueve con s = 3. La que queda protege quarks nuevos y neutros, que pesan entonces con v². Sus masas, con M_R = 10¹³ GeV:

| Lo permite | Masa, GeV |
|---|---:|
| E · v² a nivel árbol | 3 · 10⁶ |
| E² · v² a nivel árbol | 5 · 10⁴ |
| E · v² a un lazo | 7 · 10³ |
| E² · v² a un lazo | 100: **excluido** |

Fuerzas: S entre 0,24 y 0,38 parte SU(8) a unos 10¹⁷ GeV, casi en la cuerda. N30 ya aguantaba 0,3. *No espero que eso mate nada.*

### A8. Precio y premio, y qué mata la idea antes de calcular

- *Se elige:* la cuerda, los campos que se encienden (de ahí sale la regla) y S. v lo ponen las fuerzas.
- *Sale:* bottom, tau, strange, mu, down, e, V_tb y V_cb, en tamaño.
- **Muere si** en las listas de 9:0 ningún conjunto cumple a la vez: (i) s distinta de 0; (ii) una carga que E respeta y protege n y quarks nuevos; (iii) un solo up sin E; (iv) las demás familias con E. Las condiciones (i) y (ii) solas son una pregunta sobre el grupo G, y se miran las primeras.
