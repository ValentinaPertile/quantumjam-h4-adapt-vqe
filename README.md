# Romper una molécula, un qubit a la vez: H₄ con ADAPT-VQE

🥈 **Segundo puesto en el [QuantumJam 2026](https://quantumjam.com.ar)**, organizado por ITBA Computer Society.
Equipo **Schrödinger's Cats**.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ValentinaPertile/quantumjam-h4-adapt-vqe/blob/main/QuantumJam2026_H4_ADAPT_VQE.ipynb)

<p align="center">
  <img src="figuras/h4_animacion.gif" alt="Curva de energía de H4 mientras se separan los átomos" width="600">
</p>

## El desafío

Calcular con VQE la curva de energía de **H₄ lineal** (cuatro átomos de hidrógeno en fila, base STO-3G, 8 qubits) mientras se estira el enlace, y **ganarle a CCSD** en la zona donde los métodos clásicos fallan: cuando el enlace se rompe (d ≥ 1,8 Å). Todas las energías tenían que salir de **medir circuitos**, no de leer el estado del simulador.

## Resultados

- **Curva de energía:** 16 distancias entre 0,6 y 3,0 Å, todas medidas con `SamplerV2` (1,5·10⁸ shots en total).
- **Distancia de equilibrio:** Rₑ = 0,897 ± 0,002 Å (FCI: 0,890 Å).
- **Energía de disociación:** Dₑ = 313,8 ± 0,9 mHa (FCI: 313,2 mHa).
- **Zona estirada (d ≥ 1,8 Å):** le ganamos a CCSD en los 6 puntos y llegamos a precisión química (< 1,6 mHa) en los 6. El error de CCSD llega a 31 mHa.

<p align="center">
  <img src="figuras/error_h4.png" alt="Error respecto de FCI: VQE contra CCSD" width="600">
</p>

## Cómo lo resolvimos

1. **ADAPT-VQE.** En vez de un circuito fijo, el circuito se arma solo: de un menú de 90 excitaciones (mover 1 o 2 electrones), agrega en cada paso la que más baja la energía. Cada distancia usa solo las compuertas que necesita (118 a ~270 CZ).
2. **Energías certificadas sin conocer la respuesta exacta.** ADAPT se detiene cuando la desviación de la energía, √(⟨H²⟩ − ⟨H⟩²), baja de 1 mHa. Por la cota de Weinstein, eso garantiza que la energía está a menos de 1 mHa de un autovalor exacto, sin usar FCI.
3. **Mediciones reales.** Usamos `SamplerV2` en lugar de `EstimatorV2` (que en Aer calcula el valor exacto y le suma ruido gaussiano). Los 185 términos de Pauli se agrupan en 46 mediciones y los shots se reparten de forma óptima (regla de Neyman). Las barras de error se verificaron con 20 repeticiones (σ predicha 2,00 mHa, real 1,99 mHa).
4. **Validación física.** A 3,0 Å, CCSD da una energía 24 mHa por debajo de cuatro átomos de H separados, algo físicamente imposible. Nuestro resultado respeta ese límite y el principio variacional.

## Extras

- **Ruido de hardware** (modelo de la consigna, qubits en línea): el circuito pasa de 118 a 343 CZ y el error sube de 0,1 a 191 mHa.
- **Mitigación:** ZNE (plegado global y extrapolación) y **CDR**, una corrección con machine learning entrenada con circuitos casi-Clifford. CDR recupera ~90 % del error; ninguna llega a precisión química con este circuito.
- **Comparación de ansätze:** UCCSD (el del repo de los workshops) queda en 3,3 mHa a 1,8 Å; ADAPT llega a ~0 mHa con menos CZ.
- **Menos qubits:** reducción de 8 a 6 qubits con el mapeo de paridad. La energía es idéntica, pero en H₄ cuesta más compuertas y más shots.

<p align="center">
  <img src="figuras/ruido_h4.png" alt="Efecto del ruido y de la mitigación" width="600">
</p>

## Lo que aprendimos

Algunas cosas que no esperábamos y que nos cambiaron la forma de trabajar:

- **No todo lo que dice "medir" mide.** El `EstimatorV2` de Qiskit Aer calcula el valor esperado exacto leyendo el estado del simulador y, si se le pide una precisión, le suma ruido gaussiano. No hay shots reales detrás. Por eso medimos con `SamplerV2` y calculamos nosotras la energía y su barra de error.
- **Una semilla compartida puede mentir sobre el error.** Al principio, las 46 mediciones usaban la misma semilla del simulador: sus errores quedaban correlacionados y la barra de error salía un 50 % más chica de lo real (predecíamos 2,0 mHa y medíamos 3,0). Lo descubrimos repitiendo la misma medición 20 veces. Con una semilla distinta por corrida, coinciden (2,00 contra 1,99 mHa).
- **El gradiente no alcanza para saber cuándo parar.** Cortar ADAPT cuando el gradiente era chico dejaba hasta 2,4 mHa de error. La varianza de la energía es un criterio mejor: es cero solo en un autoestado y, por la cota de Weinstein, acota el error sin conocer la respuesta exacta.
- **El transpilador puede deshacer tu experimento.** Para ZNE duplicamos compuertas a propósito (CZ·CZ = identidad), pero el transpilador las cancelaba y el ruido no aumentaba. Hubo que medir sin optimizar el circuito.
- **Mitigar no es creer.** La extrapolación exponencial de ZNE dio una energía por debajo de la exacta: el mismo defecto físico que le marcábamos a CCSD. Una energía mitigada hay que chequearla como cualquier otra.
- **Menos qubits no siempre es mejor.** Sacar 2 qubits con simetrías funciona, pero en H₄ cuesta más compuertas y más shots. Lo escaso en el hardware de hoy no son los qubits, sino las compuertas de dos qubits.
- **El problema no es el algoritmo, es el ruido.** Sin ruido, el error es de 0,1 mHa. Con el ruido de la consigna y qubits en línea, el circuito triplica sus CZ y el error sube a 191 mHa. La mitigación recupera ~90 %, pero para llegar a precisión química en hardware real harían falta circuitos mucho más cortos.

## Cómo correrlo

**En Colab:** hacer clic en el botón "Open in Colab" de arriba y ejecutar todas las celdas. El notebook instala sus dependencias; tarda ~30 minutos (la mayor parte es la medición con shots).

**En tu computadora:**

```bash
pip install -r requirements.txt
jupyter notebook QuantumJam2026_H4_ADAPT_VQE.ipynb
```

El notebook ya viene ejecutado, así que se pueden ver todos los resultados sin correrlo. Si se vuelve a ejecutar, la cantidad de CZ de algunos puntos puede variar levemente (ADAPT puede elegir excitaciones distintas cuando hay empates por redondeo); las energías y las conclusiones no cambian.

**Como módulo de Python:** el código del notebook también está separado en el paquete `h4_adapt`, para reutilizarlo sin abrir el notebook. Un punto de la curva en ~20 segundos:

```bash
python ejemplo.py          # d = 2,5 Å
python ejemplo.py 1.8      # otra distancia (Å)
```

```python
import h4_adapt as h4

m = h4.molecula(h4.cadena_h4(2.5))           # molécula, integrales y referencias (HF, CCSD, FCI)
H = h4.hamiltoniano_qubits(m)                # 185 términos de Pauli en 8 qubits
ops, theta, hist = h4.adapt_vqe(H)           # ADAPT-VQE con corte certificado
circ = h4.circuito_ansatz(ops, theta)        # circuito real en cz, rz, sx, x
r = h4.medir_energia(circ, H, 1e-3)          # energía ± σ con shots reales
```

## Estructura del repositorio

```
QuantumJam2026_H4_ADAPT_VQE.ipynb   notebook completo y ejecutado (la entrega)
ejemplo.py                          un punto de la curva usando el módulo
h4_adapt/
  constantes.py                     qubits, orbitales y compuertas nativas
  molecula.py                       molécula, signo fijo de orbitales y Hamiltoniano (Jordan-Wigner)
  adapt.py                          pool de 90 excitaciones, ADAPT-VQE certificado y circuito
  medicion.py                       agrupamiento, reparto óptimo de shots y SamplerV2
  mitigacion.py                     ruido de la consigna, qubits en línea, ZNE y CDR
  paridad.py                        reducción de 8 a 6 qubits por simetrías
figuras/                            animación y gráficos del notebook
requirements.txt                    versiones fijas
```

## Limitaciones

- Base mínima (STO-3G): los resultados se comparan con FCI en la misma base, no con experimentos.
- Los parámetros se optimizan sin ruido (permitido por la consigna); en hardware real habría que medir también los gradientes.
- El modelo de ruido es una reconstrucción a partir de la descripción de la consigna.

## Equipo Schrödinger's Cats

- Valentina Pértile de la Vega
- Luana Suárez Pavicich
- Brenda Conti
- Macarena Romero Olmo

## Agradecimientos

A ITBA Computer Society por la organización del QuantumJam 2026 y por el material de los [workshops](https://github.com/Computer-Society-ITBA/quantumjam-workshops), y a los mentores por el acompañamiento.

## Referencias

- Grimsley et al., *An adaptive variational algorithm for exact molecular simulations on a quantum computer*, Nature Communications 10, 3007 (2019).
- Weinstein, *Modified Ritz method*, PNAS 20, 529 (1934).
- Temme, Bravyi, Gambetta, *Error mitigation for short-depth quantum circuits*, Physical Review Letters 119, 180509 (2017).
- Czarnik et al., *Error mitigation with Clifford quantum-circuit data*, Quantum 5, 592 (2021).
- Kandala et al., *Hardware-efficient variational quantum eigensolver for small molecules and quantum magnets*, Nature 549, 242 (2017).
