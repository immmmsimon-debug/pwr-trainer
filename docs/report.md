# How a nuclear power plant works, and how to learn it hands-on

Dec 10, 2026 · @Simon

This report has two parts. The first explains how a real pressurized water reactor plant works: the physics, the turbines, the safety systems, and why it is efficient and clean. The second shows how to learn the same ideas hands-on with the PWR Operator Trainer, a browser game that simulates the plant, with experiments, missions and discussion questions.

## Part 1: The plant at a glance

A nuclear power plant is a steam power plant whose heat comes from splitting uranium atoms instead of burning coal or gas. Everything after the reactor (the steam, turbine, generator and condenser) works the same way as in a fossil-fuel plant.

The chain of energy conversions is short:

1. **Nuclear to heat.** Uranium nuclei split (fission) in the reactor core, releasing energy that heats the fuel.
2. **Heat to steam.** Water carries the heat away and, directly or through a heat exchanger, boils water into high-pressure steam.
3. **Steam to motion.** The steam expands through a turbine and spins its shaft.
4. **Motion to electricity.** The shaft turns a generator, which converts rotation into electric current for the grid.
5. **Waste heat out.** The used steam is condensed back to water by cooling water from a river, sea or cooling tower, and pumped back to be heated again.

About two-thirds of the reactor's heat leaves through step 5. This is not a flaw of nuclear power; it is a limit set by thermodynamics on every heat engine.

The most common design, used in most of the world's reactors, is the pressurized water reactor (PWR). This report uses it as the main example.

![Layout of a pressurized water reactor plant](latex/figures/plant-layout.png)

The primary water (left) passes heat through the steam generator tubes without ever mixing with the turbine's steam. Not drawn: the pressurizer, a tall tank on the hot pipe that keeps the primary water at about 155 atmospheres so it cannot boil.

## Fission fundamentals

Fission releases about 200 MeV per uranium atom, roughly 50 million times the energy of burning one carbon atom. That ratio is why a reactor runs for 18–24 months on fuel that fits in a single room.

### Where the energy comes from

When a uranium-235 nucleus absorbs a neutron it becomes unstable and splits into two smaller nuclei (fission products), plus 2 or 3 new neutrons. A typical reaction is:

```latex
{}^{235}\text{U} + n \rightarrow {}^{141}\text{Ba} + {}^{92}\text{Kr} + 3n + \approx 200\ \text{MeV}
```

The pieces weigh slightly less than the original nucleus plus neutron. The missing mass, about 0.1 % of the total, becomes energy according to Einstein's equation:

```latex
E = \Delta m\, c^2
```

Most of that energy (about 85 %) appears as the kinetic energy of the fission fragments. They slam into neighbouring atoms within a fraction of a millimetre, and that collision energy is heat. The rest comes out as neutrons, gamma rays and, later, radioactive decay of the fragments.

### The chain reaction

Each fission releases 2–3 neutrons, and each of those can cause another fission. The multiplication factor k counts how many fissions in one generation cause fissions in the next:

| k | Name | What happens |
| --- | --- | --- |
| Less than 1 | Subcritical | The chain dies out; power falls |
| Exactly 1 | Critical | Each fission causes exactly one more; power is steady |
| Greater than 1 | Supercritical | Power rises |

A reactor at full power is exactly critical. "Critical" means steady, not dangerous. Operators raise power by making k slightly above 1 for a while, then return it to 1 at the new level.

Reactivity ρ = (k − 1) / k is the same idea written as a small number. Engineers measure it in pcm (per cent mille, 10⁻⁵).

### Moderation: slowing neutrons down

Neutrons are born moving at about 20,000 km/s. At that speed U-235 rarely captures them. Slowed to about 2 km/s (thermal speed, the speed of surrounding atoms), they are hundreds of times more likely to cause fission.

A moderator slows neutrons by letting them bounce off light nuclei, much as a billiard ball loses speed hitting another ball of the same mass. Hydrogen in water is the most common moderator; heavy water and graphite are others. In a PWR the same water is both moderator and coolant.

### Delayed neutrons: what makes control possible

About 99.35 % of fission neutrons appear instantly. The other 0.65 % (for U-235) are released seconds to a minute later, by the decay of certain fission products.

Those few delayed neutrons slow the whole chain reaction down. A neutron generation lasts about 0.0001 s on its own, but with delayed neutrons the average is closer to 0.1 s. That turns changes that would take milliseconds into changes that take seconds to minutes, slow enough for rods and control systems to follow.

If reactivity ever exceeded the delayed fraction (ρ > 0.0065), the reactor would be prompt critical: the chain would sustain itself on instant neutrons alone and power would surge in a fraction of a second. Reactor design and operation are built around never letting that happen.

### Fuel and enrichment

Natural uranium is 0.7 % U-235; the rest is U-238, which barely fissions with slow neutrons. A water-moderated reactor needs more U-235, so the uranium is enriched to about 3–5 %. That is far below the 90 % used in weapons, and a reactor physically cannot explode like a bomb.

U-238 is not wasted. Some of it absorbs a neutron and becomes plutonium-239, which also fissions. By the end of its life, a fuel assembly makes roughly a third of its energy from plutonium bred inside it.

## The reactor core and power control

A large PWR core holds about 190 fuel assemblies, each a square bundle of roughly 260 thin metal rods filled with uranium pellets. The core is about 4 m tall and 3.5 m across and sits in a steel pressure vessel with walls over 20 cm thick.

### Fuel

- **Pellets** of uranium dioxide (UO₂) ceramic, about the size of a fingertip. One pellet gives as much energy as roughly a tonne of coal.
- **Cladding** tubes of zirconium alloy hold the pellets. Zirconium barely absorbs neutrons and resists hot water.
- **Assemblies** are refuelled in stages: every 18–24 months about a third of the core is replaced, and each assembly stays in for 4–6 years.

### Three ways to control reactivity

| Method | How it works | Speed | Used for |
| --- | --- | --- | --- |
| Control rods | Rods of neutron absorbers (silver-indium-cadmium or boron carbide) slide into the fuel assemblies from above | Seconds; all rods drop by gravity in about 2 s on a trip | Fast power changes and shutdown |
| Soluble boron | Boric acid dissolved in the coolant absorbs neutrons evenly through the core | Minutes to hours | Slow changes, such as fuel burnup over the cycle |
| Burnable absorbers | Gadolinium or boron built into some fuel rods, used up as the fuel is | Months | Holding down the extra reactivity of fresh fuel |

Fresh fuel has more reactivity than needed. At the start of a cycle the coolant contains around 1,000–1,500 ppm of boron. Operators dilute it gradually as the fuel is used, reaching near zero at the end of the cycle.

### The reactor controls itself

The most important safety property of a PWR is negative temperature feedback. If power rises:

1. **Fuel heats up.** Hotter U-238 atoms absorb more neutrons over a wider range of speeds (the Doppler effect). Reactivity falls within a fraction of a second.
2. **Water heats up and expands.** Less dense water slows neutrons less well, so fewer reach the thermal speeds that cause fission. Reactivity falls further.

Both effects push power back down without any operator or machine. If the water were lost completely, moderation would stop and the chain reaction would stop with it.

This also means a PWR naturally follows its load. If the turbine takes more steam, the coolant returning to the reactor is cooler, reactivity rises, and power climbs to match. Control rods only need to trim the temperature.

Chernobyl's RBMK reactor lacked this protection: in that design, boiling of the cooling water increased reactivity. That difference is the main reason a Chernobyl-type accident cannot happen in a PWR.

## From heat to electricity

A PWR keeps its heat in three separate water loops, so radioactive water never leaves the containment building. A typical large unit turns about 3,000 MW of heat into about 1,000 MW of electricity, an efficiency near 33 %.

### The three loops

| Loop | Pressure | Temperature | What it does |
| --- | --- | --- | --- |
| Primary | About 15.5 MPa (155 times atmospheric) | About 290 °C in, 325 °C out | Pumps carry water through the core and into the steam generators. The high pressure keeps it liquid. |
| Secondary | About 7 MPa in the steam generator, below 0.01 MPa in the condenser | About 285 °C steam, about 35 °C condensate | Boils into steam, drives the turbine, condenses and is pumped back |
| Cooling water | Atmospheric | Rises by roughly 10 °C | Takes away the heat the turbine cannot use, to a river, sea or cooling tower |

### Key components

- **Reactor coolant pumps** (usually 2–4 loops, one pump each) push around 15–20 tonnes of water per second through the core.
- **Pressurizer.** A tall tank connected to the primary loop, with a steam bubble at the top. Electric heaters raise pressure and water sprays lower it. It is the only place in the primary loop where water is allowed to boil.
- **Steam generators.** Each is a vessel about 20 m tall containing thousands of U-shaped tubes. Hot primary water flows inside the tubes; secondary water outside them boils. The tube walls are the barrier between the radioactive and clean sides.
- **Turbine.** Steam first passes a high-pressure turbine, then is dried and reheated, then expands through several low-pressure turbines. The shaft turns at 1,500 or 1,800 rpm (or 3,000/3,600 rpm in smaller units).
- **Generator.** A spinning electromagnet (the rotor) inside fixed copper coils (the stator). A changing magnetic field through a coil induces a voltage, which is Faraday's law. The generator must turn in exact step with the grid: 50 Hz in Europe and most of Asia, 60 Hz in the Americas.
- **Condenser.** Thousands of tubes carrying cooling water. Condensing the steam creates a strong vacuum, which lets the steam expand further and do more work in the turbine.
- **Feedwater heaters and pumps.** Steam bled from the turbine preheats the water before it returns to the steam generators, which raises efficiency.

### Why only a third becomes electricity

The plant runs a Rankine cycle: pump liquid to high pressure, boil it, expand it through a turbine, condense it. No heat engine can beat the Carnot limit:

```latex
\eta_{max} = 1 - \frac{T_{cold}}{T_{hot}}
```

With steam at about 285 °C (558 K) and a condenser at about 35 °C (308 K), the limit is 45 %. Friction, imperfect expansion and pump work bring the real figure to around 33–37 %.

Coal and gas plants run hotter steam (up to about 600 °C) and reach 40–60 %. A PWR's steam is cooler because the primary water must stay below its boiling point even at 155 atmospheres. The trade-off is accepted because the fuel is so cheap per unit of energy that efficiency matters less than reliability.

### The energy balance in numbers

Every step of the plant obeys the steady-flow energy equation: the heat added to a stream of fluid equals its mass flow times its rise in enthalpy (h, the energy carried per kilogram). The worked figures below are for a typical 3,000 MW-thermal, four-loop PWR and are approximate.

```latex
\dot Q = \dot m\,(h_{out} - h_{in}) \approx \dot m\, c_p\, \Delta T
```

**1. Core to coolant.** The primary water enters at about 290 °C and leaves at about 325 °C, picking up about 205 kJ/kg. To carry 3,000 MW the pumps must move:

```latex
\dot m_{primary} = \frac{\dot Q_{core}}{h_{hot} - h_{cold}} \approx \frac{3{,}000{,}000\ \text{kW}}{205\ \text{kJ/kg}} \approx 15{,}000\ \text{kg/s}
```

That is roughly 15 tonnes of water every second, or a large swimming pool every three minutes.

**2. Steam generator heat transfer.** Heat flows through the tube walls in proportion to the tube area A, an overall heat-transfer coefficient U, and the log-mean temperature difference between the two sides:

```latex
\dot Q = U A\, \Delta T_{lm}, \qquad \Delta T_{lm} = \frac{\Delta T_1 - \Delta T_2}{\ln(\Delta T_1 / \Delta T_2)}
```

With primary water cooling from 325 °C to 292 °C and secondary water boiling at a steady 285 °C, ΔT₁ = 40 °C and ΔT₂ = 7 °C, so ΔT\_lm ≈ 19 °C. Moving 3,000 MW across only 19 °C needs UA ≈ 160 MW/°C, which is why each steam generator holds thousands of tubes with roughly 5,000 m² of surface.

**3. Steam production.** Feedwater arrives at about 225 °C (h ≈ 970 kJ/kg) and leaves as saturated steam at about 7 MPa (h ≈ 2,770 kJ/kg):

```latex
\dot m_{steam} = \frac{\dot Q}{h_{steam} - h_{feed}} \approx \frac{3{,}000{,}000}{2{,}770 - 970} \approx 1{,}700\ \text{kg/s}
```

About 6,000 tonnes of steam an hour flows to the turbine.

**4. The Rankine cycle, state by state.** A simplified cycle with no reheat or feedwater heating shows where the energy goes (values from steam tables, per kg of steam):

| State | Where | Pressure | Temperature | Enthalpy h (kJ/kg) | Condition |
| --- | --- | --- | --- | --- | --- |
| 1 | Condenser outlet | 5.6 kPa | 35 °C | 147 | Saturated liquid |
| 2 | Feed pump outlet | 7 MPa | 35 °C | 156 | Compressed liquid |
| 3 | Steam generator outlet | 7 MPa | 286 °C | 2,773 | Dry saturated steam |
| 4 | Turbine exhaust | 5.6 kPa | 35 °C | 1,932 | Wet steam, 74 % vapour |

```latex
w_{turbine} = h_3 - h_4 = 841, \quad w_{pump} = h_2 - h_1 = 9, \quad q_{in} = h_3 - h_2 = 2{,}617\ \text{kJ/kg}
```

```latex
\eta_{cycle} = \frac{w_{turbine} - w_{pump}}{q_{in}} = \frac{841 - 9}{2{,}617} \approx 32\ \%
```

Real plants add a moisture separator-reheater and six or seven feedwater heaters (see the efficiency section), which lift this to about 34–36 %.

**5. Heat rejected and cooling water.** What the turbine does not convert, about 2,000 MW, must go to the cooling water. With a 10 °C temperature rise:

```latex
\dot m_{cw} = \frac{\dot Q_{out}}{c_p\,\Delta T} = \frac{2{,}000{,}000\ \text{kW}}{4.18 \times 10} \approx 48{,}000\ \text{kg/s}
```

That is about 48 m³ of water a second, more than the flow of many rivers, which is why plants sit on coasts, large rivers or lakes, or use cooling towers that evaporate part of the water instead.

**Try it in the trainer:** [Experiment 1](#mz386y0cvp4.47446) checks this energy balance live, and [Experiment 2](#mz386y0cvp4.48156) shows what warmer cooling water does to it.

## How turbines and generators work

A steam turbine turns the energy stored in hot, high-pressure steam into fast-moving jets, and the jets push on rows of curved blades fixed to a shaft. The generator then turns that shaft rotation into electric current by spinning a magnet inside coils of copper.

![Steam path through a large PWR turbine-generator, approximate values](latex/figures/turbine-steam-path.png)

Steam passes a high-pressure turbine, then a moisture separator-reheater, then three huge low-pressure turbines, all turning one shaft. About a third of the steam is bled off along the way to preheat the water returning to the steam generators.

### From enthalpy to velocity: nozzles

Fixed blades shaped as nozzles let the steam drop in pressure and speed up. With no heat lost and negligible entry speed, the energy equation gives the jet velocity:

```latex
\frac{V^2}{2} = h_{in} - h_{out} \quad\Rightarrow\quad V = \sqrt{2\,\Delta h}
```

A drop of only 100 kJ/kg produces a jet of about 450 m/s, faster than a commercial airliner. The whole turbine has about 840 kJ/kg to use, which in one step would mean jets near 1,300 m/s, far faster than any blade can survive. So the expansion is split into many stages, each taking a small slice.

### From velocity to torque: blades

Moving blades turn the jet around, and changing the steam's direction pushes the blades. The Euler turbine equation gives the work per kilogram of steam from the blade speed U and the change in the steam's swirl velocity V\_θ:

```latex
w = U\,(V_{\theta,in} - V_{\theta,out}), \qquad U = \omega r = \frac{2\pi n}{60}\, r
```

At 1,800 rpm a blade tip 2 m from the shaft moves at about 380 m/s. The best efficiency comes when blade speed is roughly half the jet speed, which is another reason to use many moderate stages.

| Blade type | Where pressure drops | How it pushes | Typical use |
| --- | --- | --- | --- |
| Impulse | Only in the fixed nozzles | Jet hits curved moving blades like water on a water-wheel | First stages, where steam is dense |
| Reaction | In both fixed and moving blades | Moving blades are also nozzles; steam leaving them pushes back, like a rotating lawn sprinkler | Most later stages |

### Turbine power and efficiency

The shaft power is the steam flow times its enthalpy drop:

```latex
\dot W_{turbine} = \dot m\,(h_{in} - h_{out})
```

Real blades lose energy to friction, leakage around blade tips and turbulence. The isentropic efficiency compares the actual drop with the ideal, frictionless drop at the same exit pressure:

```latex
\eta_T = \frac{h_{in} - h_{out}}{h_{in} - h_{out,s}}
```

The 1,932 kJ/kg exhaust in the cycle table above assumes η\_T = 0.85. Of the roughly 1,700 kg/s of steam, around a third is bled off at intermediate stages to preheat feedwater, and the rest expands to the condenser. Together the shaft delivers just over 1,000 MW.

### Why the low-pressure turbines are so big

Steam expands enormously as its pressure falls. Its specific volume is about 0.027 m³/kg at 7 MPa and about 19 m³/kg as wet exhaust at 5.6 kPa, roughly 700 times larger. To pass that volume the plant uses one high-pressure turbine followed by two to four double-flow low-pressure turbines, whose last blades can be 1.4–1.9 m long.

### The moisture problem and reheat

PWR steam starts only just dry, so it becomes wet as it expands. Without help, the exhaust would be about 26 % water droplets, and droplets hitting blades at hundreds of metres per second erode them. After the high-pressure turbine, a moisture separator-reheater drains the water and reheats the steam with a little live steam before the low-pressure turbines. This keeps the exhaust near 10–12 % moisture and adds a few percent to efficiency.

### The generator

The rotor is an electromagnet fed with direct current. As it spins, its magnetic field sweeps past three sets of copper windings in the stationary stator, inducing a voltage in each by Faraday's law:

```latex
\mathcal{E} = -N\,\frac{d\Phi}{dt} \quad\Rightarrow\quad E_{rms} = 4.44\, f\, N\, \Phi_{max}
```

The output frequency is fixed by the speed n (rpm) and the number of magnetic poles p:

```latex
f = \frac{p\, n}{120}
```

A four-pole generator at 1,800 rpm gives 60 Hz (the Americas); at 1,500 rpm it gives 50 Hz (Europe and most of Asia). Large nuclear units use these "half-speed" machines because their huge low-pressure blades could not survive 3,600 rpm.

The three windings are 120° apart, giving three-phase power:

```latex
P = \sqrt{3}\, V_L\, I_L \cos\varphi
```

At 24 kV and a power factor of 0.9, 1,000 MW needs about 27,000 A in each phase. A step-up transformer raises the voltage to 345–500 kV, cutting the current to about 1,300 A. Line losses scale with I²R, so this cuts them by a factor of several hundred. Generators of this size are about 98.5–99 % efficient and are cooled with hydrogen gas and water.

### Control and protection

Governor valves at the turbine inlet set the steam flow and therefore the power. Once the generator is connected, the grid locks its speed, so opening the valves raises megawatts rather than rpm. If the load is suddenly lost, emergency stop valves slam shut in a fraction of a second; an overspeed trip near 110 % speed is the last line of defence against the rotor tearing itself apart. In most PWRs a turbine trip at high power also trips the reactor.

**Try it in the trainer:** [Experiment 4](#mz386y0cvp4.49731) changes turbine efficiency, and [Experiment 5](#mz386y0cvp4.50349) shows how reheat controls exhaust moisture.

## Safety

Stopping a reactor is easy; the rods drop in about 2 seconds. The real safety challenge is cooling the fuel afterwards, because it keeps making heat for days.

### Decay heat

Fission products are radioactive, and their decay releases heat even after the chain reaction stops. For a 3,000 MW reactor:

| Time after shutdown | Decay heat (share of full power) | Approximate heat |
| --- | --- | --- |
| Immediately | About 6–7 % | About 200 MW |
| 1 hour | About 1–1.5 % | About 30–45 MW |
| 1 day | About 0.4 % | About 12 MW |
| 1 week | About 0.2 % | About 6 MW |

Without cooling, that heat would boil off the water and melt the fuel within hours. Every major reactor accident has been, at its core, a failure to remove this heat.

### Barriers between the fuel and the public

Radioactive material must get through four barriers in a row to escape:

1. **The fuel pellet**, a ceramic that traps most fission products inside its crystal structure.
2. **The cladding**, sealed zirconium tubes around the pellets.
3. **The reactor coolant system**, the steel vessel, pipes and steam generator tubes.
4. **The containment building**, a steel-lined, reinforced-concrete structure around 1–1.5 m thick, designed to hold in steam and pressure from the worst design accident.

### Defence in depth and redundancy

Plants are designed in layers: prevent abnormal events, detect and control them if they happen, and limit their consequences if control fails. No single layer is trusted on its own.

- **Redundancy.** Every safety system has at least two complete, independent trains, each able to do the whole job. Protection systems use four sensor channels and trip the reactor when any two agree (2-out-of-4 logic).
- **Diversity.** Backups work differently from what they back up. For example, one auxiliary feedwater pump is driven by a steam turbine so it still runs if all AC power is lost.
- **Separation.** Redundant trains are in different rooms with fire barriers, so one fire or flood cannot disable both.
- **Fail-safe design.** Control rods are held up by electromagnets; if power is lost, they fall in.
- **Emergency power.** If the grid fails, diesel generators start within about 10 seconds. Batteries keep instruments and controls alive for hours more.
- **Emergency core cooling.** High- and low-pressure pumps inject borated water if coolant is lost. Many designs add accumulator tanks that discharge by gas pressure without any pump.

![Defence in depth in a PWR: barriers and the redundant systems that protect them](latex/figures/safety-barriers.png)

Radioactive material must break through all four barriers to reach the public. The safety systems on the right exist to keep the inner barriers intact: if the chain reaction is stopped and the fuel stays cool, the pellets and cladding never fail in the first place.

### Lessons from accidents

| Accident | Reactor | What happened | What changed |
| --- | --- | --- | --- |
| Three Mile Island, USA, 1979 | PWR | A relief valve stuck open; misleading indications led operators to turn off emergency cooling. The core partly melted, but containment held and the release was small. | Operator training on simulators, symptom-based procedures, better instruments, control room redesign, and the industry's Institute of Nuclear Power Operations |
| Chernobyl, USSR, 1986 | RBMK (graphite-moderated, boiling water) | During a test, unstable low-power operation and a design with positive steam feedback caused a power surge that destroyed the reactor. There was no full containment. | Design changes to all RBMKs, international peer review through the World Association of Nuclear Operators, and a strong emphasis on safety culture |
| Fukushima Daiichi, Japan, 2011 | BWR | Reactors shut down safely in the earthquake, but a tsunami flooded the diesel generators and electrical rooms. With no power for cooling, three cores melted. | Flood and earthquake defences reassessed, portable backup pumps and generators kept on site, filtered vents, and stronger independent regulators |

The common thread is the loss of cooling, either through operator error, unsafe design or external events beyond the design basis. Newer "passive" designs such as the AP1000 can cool the core for three days using only gravity, natural circulation and stored water.

### Safety by the numbers

The safety features above rest on a handful of physical relationships. Each one below explains why a particular design choice works.

**Self-limiting power.** A change in temperature changes reactivity through two coefficients, both negative in a PWR:

```latex
\Delta\rho = \alpha_D\,\Delta T_{fuel} + \alpha_M\,\Delta T_{moderator}, \qquad \alpha_D \approx -2\ \text{to}\ -4\ \tfrac{\text{pcm}}{^\circ\text{C}}, \quad \alpha_M \approx -10\ \text{to}\ -50\ \tfrac{\text{pcm}}{^\circ\text{C}}
```

If something adds 100 pcm of reactivity, the fuel only needs to warm by a few tens of degrees for the Doppler effect alone to cancel it. Power rises a little, then settles, with no operator action.

**Slow, controllable response.** For a small reactivity step ρ below the delayed-neutron fraction β (0.0065), power grows with a stable period T of roughly:

```latex
T \approx \frac{\beta - \rho}{\lambda\,\rho}, \qquad \lambda \approx 0.08\ \text{s}^{-1}
```

A 100 pcm step gives T ≈ (650 − 100) / (0.08 × 100) ≈ 70 s: power multiplies by e (2.7 times) only every 70 seconds, plenty of time for automatic rods. Above β the period collapses to milliseconds, which is why reactors are designed so no single failure can add that much reactivity.

**Decay heat.** A widely used approximation (the Way–Wigner formula) gives decay heat as a fraction of the previous power P₀, with t the time since shutdown and T\_op the time the reactor ran, both in seconds:

```latex
\frac{P_{decay}}{P_0} \approx 0.066\left[t^{-0.2} - (t + T_{op})^{-0.2}\right]
```

For a reactor that ran a year, this gives about 1 % after an hour, 0.5 % after a day and 0.25 % after a week, matching the table above to within the accuracy of the formula.

**Water needed to remove decay heat.** Steam generators remove decay heat by boiling feedwater, so the flow needed is the heat divided by the energy to turn cold feedwater into steam (about 2,600 kJ/kg):

```latex
\dot m_{feed} = \frac{\dot Q_{decay}}{h_{steam} - h_{feed}} \approx \frac{195{,}000\ \text{kW}}{2{,}600\ \text{kJ/kg}} \approx 75\ \text{kg/s just after shutdown}
```

That is under 5 % of full-power feed flow, and it falls to around 10 kg/s within an hour. This is why a single small auxiliary feedwater pump, even one driven by steam rather than electricity, can keep the core safe.

**Natural circulation.** If all coolant pumps stop, water still circulates because cold water is denser than hot. The driving pressure is the density difference times gravity times the height between the core and the steam generators:

```latex
\Delta p = (\rho_{cold} - \rho_{hot})\, g\, H \approx (750 - 660) \times 9.81 \times 10 \approx 9\ \text{kPa}
```

That is small, but enough to carry several percent of full flow, which is more than decay heat needs. Plants place the steam generators above the core on purpose.

**Redundancy.** If one safety train fails on demand with probability p, and trains fail independently, the chance that all n fail together is:

```latex
P_{all\ fail} = p^{\,n} \qquad \text{e.g. } p = 0.01: \quad n = 2 \Rightarrow 10^{-4}, \quad n = 3 \Rightarrow 10^{-6}
```

The catch is the word independently. A flood, fire or design flaw can disable every train at once (a common-cause failure), as the tsunami did at Fukushima. That is why redundant trains are also separated physically and made diverse in how they work.

**Two-out-of-four voting.** With four sensor channels that each fail with probability q, a false trip needs two channels to fail tripped, and a missed trip needs three to fail silent:

```latex
P_{false\ trip} \approx \binom{4}{2} q^2 = 6q^2, \qquad P_{missed\ trip} \approx \binom{4}{3} q^3 = 4q^3
```

With q = 0.001, a missed trip has a probability of about 4 in a billion, and one channel can still be taken out for testing.

**Thermal limits.** Three numbers define "the fuel is safe":

| Limit | Meaning | Typical value |
| --- | --- | --- |
| DNBR = q″\_critical / q″\_actual | How far the fuel surface heat flux is from the point where a steam film blankets the rod and its temperature jumps | At least about 1.3; about 2 or more in normal operation |
| Fuel centreline temperature | Hottest point inside the pellet | Normally under about 1,800 °C; UO₂ melts near 2,800 °C |
| Peak cladding temperature in an accident | Above it, zirconium reacts violently with steam, releasing heat and hydrogen | 1,204 °C (2,200 °F) regulatory limit |

The zirconium–steam reaction is what produced the hydrogen that exploded in the Fukushima reactor buildings, which is why newer plants install passive hydrogen recombiners inside containment.

**Try it in the trainer:** missions 6, 7, 8, 13 and 14 put these systems to work (see [What each mission teaches](#mz386y0cvp4.53255)), and the redundancy board lets you fail diesels and protection channels one at a time.

## Reactor types compared

Every reactor needs fuel, a coolant to carry heat away and (for most designs) a moderator to slow neutrons. The choices of coolant and moderator define the type.

| Type | Fuel | Moderator | Coolant | Key feature | Examples |
| --- | --- | --- | --- | --- | --- |
| Pressurized water reactor (PWR) | Enriched uranium, 3–5 % | Water | Water at high pressure, no boiling | Separate steam loop keeps radioactivity out of the turbine | Most reactors in the US, France, China; Russian VVER |
| Boiling water reactor (BWR) | Enriched uranium | Water | Water boiling in the core | Steam goes straight from the reactor to the turbine, so fewer parts but a radioactive turbine | US, Japan, Sweden; Fukushima Daiichi |
| Pressurized heavy water reactor (PHWR) | Natural uranium | Heavy water | Heavy water at high pressure | No enrichment needed; refuelled while running | CANDU in Canada; India |
| RBMK | Slightly enriched uranium | Graphite | Boiling water in pressure tubes | Positive feedback from steam; no full containment | Chernobyl; a few still run in Russia with fixes |
| Gas-cooled reactor (AGR, HTGR) | Enriched uranium | Graphite | Carbon dioxide or helium | Hotter outlet gas gives higher efficiency | UK AGRs; China's HTR-PM |
| Fast reactor | Plutonium or highly enriched uranium | None | Liquid sodium or lead | Fast neutrons can breed more fuel than they burn and consume long-lived waste | Russia's BN-600 and BN-800 |
| Small modular reactor (SMR) | Usually enriched uranium | Usually water | Varies | Under about 300 MWe, built in factories, often relying on passive cooling | Designs such as NuScale, BWRX-300; a few operating in Russia and China |

Designs are also grouped by generation. Generation II covers most plants operating today, built from the 1970s to 1990s. Generation III and III+ plants (such as the AP1000 and EPR) add passive safety and longer lives. Generation IV designs (fast, gas-cooled, molten-salt) aim for higher temperatures, better fuel use and less long-lived waste.

## Fuel cycle and waste

A 1,000 MWe reactor uses about 20–30 tonnes of fuel a year. A coal plant of the same size burns around 3 million tonnes of coal, roughly 100,000 times more by mass.

### From mine to reactor

1. **Mining and milling.** Uranium ore is mined and processed into a concentrate called yellowcake (U₃O₈).
2. **Conversion.** Yellowcake is converted to uranium hexafluoride (UF₆), which becomes a gas when warm.
3. **Enrichment.** Centrifuges spin UF₆ gas to separate the slightly lighter U-235, raising its share from 0.7 % to 3–5 %.
4. **Fuel fabrication.** Enriched uranium is made into UO₂ powder, pressed and baked into pellets, and sealed into fuel rods and assemblies.
5. **Power generation.** Each assembly spends 4–6 years in the reactor.
6. **Spent fuel storage.** Used fuel goes into a deep pool of water on site for at least 5–10 years to cool, then into sealed steel-and-concrete dry casks.
7. **Reprocessing or disposal.** Some countries (such as France) chemically separate the leftover uranium and plutonium to make new fuel. Others treat spent fuel as waste for direct disposal.

### What is in spent fuel

Spent fuel is still about 95 % uranium. About 1 % is plutonium and 3–4 % is fission products. The fission products are intensely radioactive at first, but most of their radioactivity decays within a few hundred years. A few long-lived elements (some plutonium and other heavy elements) remain hazardous for many thousands of years.

### Where it goes

The volume is small: all the spent fuel ever produced in the United States would roughly fill a football field to a depth of about 10 m. Today it sits safely in pools and dry casks at plant sites. The long-term answer most countries have chosen is a deep geological repository, hundreds of metres down in stable rock. Finland's Onkalo facility is the first in the world built for this purpose.

## Why it is so efficient

Nuclear power is efficient in two ways that matter more than its 33–36 % thermal efficiency: it gets enormous energy from very little fuel, and it runs at full power almost all year.

### Three different kinds of efficiency

| Kind | Definition | Nuclear PWR | For comparison |
| --- | --- | --- | --- |
| Thermal efficiency | Electricity out ÷ heat in | About 33–36 % | Coal about 40 %; gas combined cycle up to about 60 % |
| Fuel energy density | Heat released per kilogram of fuel | About 3 million times coal | Set by nuclear versus chemical bonds |
| Capacity factor | Energy actually made ÷ energy at full power all year | Over 92 % in the US | Nearly twice gas and coal plants; about three times wind and solar |

### Energy from a kilogram of fuel

Each fission releases about 200 MeV (3.2 × 10⁻¹¹ J). A kilogram of U-235 holds 2.56 × 10²⁴ atoms:

```latex
\frac{E}{m} = \frac{(200\ \text{MeV})(1.602 \times 10^{-13}\ \text{J/MeV})(6.022 \times 10^{23}\ \text{mol}^{-1})}{0.235\ \text{kg/mol}} \approx 8.2 \times 10^{13}\ \text{J/kg}
```

Coal releases about 2.4 × 10⁷ J/kg when burned, so fission gives roughly 3.4 million times more energy per kilogram. Chemical reactions rearrange electrons, with energies of a few electron-volts; fission rearranges the nucleus itself, with energies of millions of electron-volts.

### How much fuel a year

A 3,000 MW-thermal reactor running 92 % of the year produces:

```latex
E_{th} = 3{,}000\ \text{MW} \times 0.92 \times 3.16 \times 10^{7}\ \text{s} \approx 8.7 \times 10^{16}\ \text{J}
```

Dividing by 8.2 × 10¹³ J/kg, only about 1 tonne of uranium and plutonium atoms actually splits each year. By E = mc², the mass that disappears is:

```latex
\Delta m = \frac{E}{c^2} = \frac{8.7 \times 10^{16}}{(3.0 \times 10^{8})^2} \approx 1\ \text{kg}
```

About one kilogram of matter turned into energy powers roughly 8 TWh of electricity, the yearly output of a large plant.

Engineers measure fuel use as burnup: heat produced per tonne of uranium loaded. Modern PWR fuel reaches about 45–55 gigawatt-days per tonne:

```latex
\text{fuel loaded per year} = \frac{3{,}000\ \text{MW} \times 0.92 \times 365\ \text{d}}{50{,}000\ \text{MWd/t}} \approx 20\ \text{t of uranium}
```

So only about 5 % of the heavy atoms are split before the fuel is removed; the rest is why spent fuel is still mostly uranium.

### Running all the time

```latex
CF = \frac{E_{actual}}{P_{rated} \times 8{,}760\ \text{h}}, \qquad E = 1{,}000\ \text{MW} \times 8{,}760\ \text{h} \times 0.92 \approx 8.1\ \text{TWh/yr}
```

US nuclear plants produced maximum power more than 92 % of the time in 2020, according to the [US Department of Energy](https://www.energy.gov/ne/articles/nuclear-power-most-reliable-energy-source-and-its-not-even-close), nearly twice the rate of gas and coal plants and about three times that of wind and solar. Fuel is cheap and tiny, so the plant never waits for deliveries, and refuelling outages come only every 18–24 months.

### How the cycle squeezes out more work

Any heat engine is limited by the average temperature at which it takes in heat, T\_m, and the temperature at which it rejects heat:

```latex
\eta_{ideal} = 1 - \frac{T_{cold}}{T_m}, \qquad T_m = \frac{q_{in}}{s_{out} - s_{in}}
```

PWR designers raise T\_m and lower T\_cold in four ways:

1. **Feedwater heating.** Steam bled from the turbine preheats feedwater from 35 °C to about 225 °C, so the steam generator never has to heat cold water. That lifts T\_m from about 220 °C (493 K) to about 280 °C (555 K), raising the ideal efficiency from 38 % to 45 %.
2. **Deep condenser vacuum.** Condensing at 35 °C and about 5.6 kPa instead of 100 °C at atmospheric pressure lowers T\_cold by 65 °C and gives the turbine about 45 % more enthalpy drop to work with.
3. **Moisture separation and reheat.** Drying and reheating the steam halfway through cuts the friction losses from water droplets.
4. **Size.** Huge turbines and generators have proportionally smaller leakage and friction losses, reaching 85–90 % turbine efficiency and 99 % generator efficiency.

The ceiling is the reactor coolant itself: water must stay liquid at 155 atmospheres, which caps steam at about 285 °C. Gas-cooled and sodium-cooled reactors run hotter and reach 40 % or more.

**Try it in the trainer:** [Experiment 3](#mz386y0cvp4.49072) measures the gain from each feedwater heater, and [Experiment 8](#mz386y0cvp4.52584) challenges you to push the cycle past 40 %.

## Why it is clean energy

A nuclear plant makes no carbon dioxide while it runs, because nothing burns. Over its whole life, counting mining, enrichment and construction, it emits about as little CO₂ per kWh as wind power.

### No burning, no CO₂

A coal plant gets its heat by oxidising carbon, and every kilogram of carbon burned must leave as 3.67 kg of CO₂:

```latex
\text{C} + \text{O}_2 \rightarrow \text{CO}_2 + 393.5\ \text{kJ/mol}
```

That is about 8.9 MJ of heat per kilogram of CO₂. A coal plant at 38 % efficiency needs 3.6 MJ / 0.38 ≈ 9.5 MJ of heat for each kWh of electricity, so:

```latex
\text{CO}_2\ \text{per kWh} \approx \frac{9.5\ \text{MJ}}{8.9\ \text{MJ/kg}} \approx 1\ \text{kg}
```

Fission involves no chemistry with oxygen or carbon. The "products" of the reaction are the fission fragments, which stay locked inside the sealed fuel rods:

```latex
{}^{235}\text{U} + n \rightarrow \text{fission products} + 2\text{–}3\,n + 200\ \text{MeV} \qquad \text{(no CO}_2\text{, no exhaust gas)}
```

The only thing that leaves the plant in bulk is warm water or water vapour from the cooling system.

### CO₂ avoided by one reactor

Using the lifecycle medians in the chart below, one 1,000 MW reactor making 8.1 TWh a year avoids, compared with coal:

```latex
8.1 \times 10^{9}\ \text{kWh} \times (820 - 12)\ \text{g/kWh} \approx 6.5\ \text{million tonnes of CO}_2\ \text{per year}
```

Compared with a gas combined-cycle plant (490 g/kWh) the saving is about 3.9 million tonnes a year.

### Lifecycle emissions compared

![IPCC AR5 (2014) median values, as tabulated on Wikipedia · 11 electricity sources](latex/figures/lifecycle-emissions.png)

A reactor emits no CO₂ while running; its small footprint comes from mining, enriching and fabricating fuel and from building the plant. A 2021 UNECE study put nuclear even lower, at 5.1 g per kWh.

### Air, water and waste

- **No air pollution from the reactor.** There is no smoke stack, so no sulphur dioxide, nitrogen oxides, fine particles or mercury, the pollutants from coal that cause acid rain, smog and lung disease.
- **Waste is small and fully contained.** A large reactor produces about 20 tonnes of spent fuel a year. A coal plant of the same output burns around 3 million tonnes of coal, sending millions of tonnes of CO₂ into the air and leaving hundreds of thousands of tonnes of ash. Every gram of nuclear waste is tracked, shielded and stored.
- **Radiation releases are tiny.** Routine releases are monitored and add only a small fraction of the radiation people receive from natural background sources.

Clean does not mean free of impact. Uranium mining disturbs land and leaves tailings, warm cooling water affects rivers and sea life, and long-lived waste needs safe storage for thousands of years. The point is that these impacts are small and contained compared with the energy produced, while fossil fuels release their waste straight into the shared atmosphere.

## Why it matters

Nuclear power makes about 9 % of the world's electricity from about 440 reactors, and over its life cycle it is among the lowest-carbon sources available. It also runs at full power almost all the time, day and night, whatever the weather.

### Nuclear power today

| Measure | Figure | Period | Source |
| --- | --- | --- | --- |
| Operable reactors worldwide | 444 | December 2026 | [World Nuclear Association](https://world-nuclear.org/information-library/current-and-future-generation/nuclear-power-in-the-world-today) |
| Net operable capacity | 406,819 MWe (about 407 GW) | December 2026 | [World Nuclear Association](https://world-nuclear.org/information-library/current-and-future-generation/nuclear-power-in-the-world-today) |
| Electricity generated | 2,701 TWh | 2025 | [World Nuclear Association](https://world-nuclear.org/information-library/current-and-future-generation/nuclear-power-in-the-world-today) |
| Share of world electricity | About 9 % | 2025 | [World Nuclear Association](https://world-nuclear.org/information-library/current-and-future-generation/nuclear-power-in-the-world-today) |
| Reactors under construction | 82 (89,780 MWe gross) | December 2026 | [World Nuclear Association](https://world-nuclear.org/information-library/current-and-future-generation/nuclear-power-in-the-world-today) |
| Operating US reactors | 93, at 54 plants in 28 states | August 2023 | [US Energy Information Administration](https://www.eia.gov/energyexplained/nuclear/nuclear-power-plants.php) |
| Share of US electricity | About 20 % (19 % in 2021) | Every year since 1990 | [US Energy Information Administration](https://www.eia.gov/energyexplained/nuclear/nuclear-power-plants.php) |

Some countries rely on it far more. In 2025 nuclear made 68 % of France's electricity, 65 % of Slovakia's and 55 % of Ukraine's, and fourteen countries got at least a quarter of their power from it.

### Challenges

- **Cost and construction time.** Large plants cost many billions of dollars and recent Western projects, such as Vogtle 3 and 4 in the US and Flamanville 3 in France, finished years late and well over budget. Running costs are low, but the up-front cost is high.
- **Long-lived waste.** The volume is small and safely stored today, but most countries have yet to open a permanent repository.
- **Accident risk and public trust.** Serious accidents are rare, but their effects on land and public confidence last for decades.
- **Proliferation.** Enrichment and reprocessing can be misused to make weapons material, so the International Atomic Energy Agency inspects civilian programmes.
- **Flexibility.** Plants can follow demand (France's do), but their economics favour running flat out, which fits less easily beside large amounts of variable wind and solar.

## Part 2: Learning it with the PWR Operator Trainer

The PWR Operator Trainer is a browser game in which you run a 3,000 MW pressurized water reactor plant like the one described above. Behind the screen, a physics model recalculates the whole plant 100 times per simulated second: reactor power, temperatures, pressures, steam flow, turbine work and condenser vacuum. Anything you change ripples through the plant the way it would in a real one, so every idea in Part 1 can be tried, measured and checked.

### The play loop

![The play loop: mission, operate, physics, score](latex/figures/play-loop.png)

Pick a mission from the **Missions** button. You read the plant on the animated P&ID or 3D model, act on the control board or in the Thermodynamics lab, and the physics model answers. Speed buttons run time at 1×, 5× or 20×, or pause it. The loop repeats until every objective is met or the plant fails, and the debrief explains what happened.

### Scoring

| Item | What it means |
| --- | --- |
| Objectives | Goals to reach, such as "push condenser pressure above 9 kPa". All must be met to win. |
| Rules | Limits not to break, such as "keep the turbine on line". Each broken rule costs a star. |
| Fail conditions | Core damage, or a mission-specific failure, ends the mission. |
| Stars | 3 minus rules broken, at least 1 for a win. Your best score is saved in the browser. |

### The main screens

| Screen | What it is for |
| --- | --- |
| **Simulator** tab | The plant itself: P&ID or 3D model, control board, readouts, trends, alarms, redundancy board and the **Thermodynamics lab** |
| **How it works** tab | A plain-language tour of the plant, the three cooling loops, and how the turbine and generator make electricity |
| **Equations** tab | Every equation the simulator uses, with an explanation and live values from the running plant |
| **Chernobyl 1986** tab | A replay of the 1986 accident showing why positive feedback is dangerous |
| **Reactor designer** tab | Design your own reactor or build one by dragging components, with challenges and hints |
| **Guided tour** button | A step-by-step walk through every part of the screen; the best place to start |
| **Click any component** | Opens its explanation, the equations that govern it and its live values |

The Thermodynamics lab is where most thermodynamics learning happens. It sits below the readouts on the Simulator tab and lets you reshape the steam cycle live. In the Efficiency Hunt mission the reactor holds a steady 3,000 MW of heat, so every change in electrical output is purely a change in how well the cycle turns heat into work.

## Where each idea lives in the game

Nearly every topic in Part 1 and in an introductory thermodynamics course has a control you can move and a number you can watch. Use this table to find them.

| Concept | Where to look | What to try |
| --- | --- | --- |
| First law for steady flow (Q − W = ṁΔh) | Lab readouts: heat in, turbine work, pump work, heat out | Check that W\_t − W\_p = Q\_in − Q\_out for any setting |
| Second law and the Carnot limit | Lab readouts: cycle efficiency next to the Carnot limit | Change cooling water temperature and watch both move; the cycle never beats Carnot |
| Rankine cycle and the T–s diagram | Lab: T–s diagram with its saturation dome | Identify heat added, expansion, heat rejected and feedwater heating by colour |
| Saturation: boiling point depends on pressure | Pressurizer (15.5 MPa keeps 326 °C water liquid); condenser pressure row shows its saturation temperature | Raise cooling water temperature and see condenser pressure follow the saturation curve |
| Isentropic efficiency of a turbine | Lab slider: turbine isentropic efficiency | Lower it to 70 %: the expansion line on the T–s diagram leans right as entropy is generated |
| Pump work and back-work ratio | Lab readouts: pump work and back-work ratio; feed pump efficiency slider | Compare pump work (about 11 kJ/kg) with turbine work (about 760 kJ/kg) |
| Regeneration (feedwater heating) | Lab slider: number of feedwater heaters; feedwater temperature row | Go from 0 to 7 heaters and record efficiency at each step |
| Reheat and steam quality | Lab: reheater switch, reheat temperature, crossover pressure; LP exhaust quality row | Switch the reheater off and watch quality fall and the moisture warning appear |
| Heat exchangers (effectiveness–NTU) | Lab: cooling water pumps, tube cleanliness; cooling water rise row | Foul the tubes to 50 % and see condenser pressure rise |
| Partial pressures (Dalton's law) | Lab slider: air in-leakage | Add 5 kPa of air: condenser pressure rises by the air's partial pressure |
| Heat capacity and stored energy | Tavg trend after a load change | Drop load 30 % and watch Tavg climb as the coolant stores the extra heat |
| Mass and energy balance with two phases | SG level trend; pressurizer level | Trip a feed pump and watch level fall as steam leaves faster than water arrives |
| Natural convection (buoyancy) | Reactor Coolant Pump Trip and Station Blackout missions | Stop all pumps after a trip and watch flow continue on density difference alone |
| Decay heat | After any reactor trip: core heat readout | Note core heat falling from about 6.5 % of full power to under 1 % within an hour of simulated time |
| Redundancy and 2-out-of-4 voting | Redundancy board below the readouts | Fail one protection channel (no trip), then a second (trip); fail one diesel during a loss of power |

## Experiments in the Thermodynamics lab

These eight experiments take a learner from reading a Rankine cycle to optimising one, and test the ideas in Part 1's sections on heat to electricity, turbines and efficiency. Each changes one setting at a time, so its effect can be measured on its own. The expected results come from the game itself at full power, with every other setting at design.

**Before you start.** Choose Free Play from the Missions board, or the Efficiency Hunt mission. Scroll to the Thermodynamics lab below the readouts, and press **Reset to design** before each experiment. Give the plant 20–30 seconds (or run at 5×) after each change, because the condenser takes time to settle.

### 1. Read the cycle and check the first law

1. At design settings, record heat in Q\_in, turbine work W\_t, pump work W\_p, heat out Q\_out, cycle efficiency and the Carnot limit.
2. Find each process on the T–s diagram using its colour.

**Expected:** Q\_in ≈ 2,098, W\_t ≈ 758, W\_p ≈ 10.8, Q\_out ≈ 1,351 kJ/kg; efficiency 35.6 %, Carnot limit 44.5 %.

```latex
W_t - W_p = Q_{in} - Q_{out} \qquad 758 - 10.8 \approx 2{,}098 - 1{,}351 \approx 747\ \text{kJ/kg}
```

```latex
\eta = \frac{W_t - W_p}{Q_{in}} = \frac{747}{2{,}098} \approx 35.6\ \%, \qquad \eta_{Carnot} = 1 - \frac{T_C}{T_H}
```

**Questions.** Why must Q\_in − Q\_out equal the net work? Which area on the T–s diagram represents the net work? Why is the real cycle about 9 points below Carnot?

### 2. Cooling water temperature (the cold reservoir)

Move **Cooling water inlet** from 5 °C to 35 °C (or press the Hot summer day preset).

| Cooling water | Condenser pressure | Condensing temperature | Cycle efficiency | Carnot limit | Output |
| --- | --- | --- | --- | --- | --- |
| 5 °C | 2.5 kPa | 21 °C | 37.9 % | 47.1 % | 1,100 MWe |
| 15 °C | 4.4 kPa | 31 °C | 36.4 % | 45.4 % | 1,056 MWe |
| 25 °C | 7.7 kPa | 41 °C | 34.8 % | 43.7 % | 1,009 MWe |
| 32 °C | 11.0 kPa | 48 °C | 33.9 % | 42.4 % | 981 MWe |
| 35 °C | 12.8 kPa | 51 °C | 33.4 % | 41.9 % | 966 MWe |

**What it shows.** The condenser pressure is simply the saturation pressure at the condensing temperature, so warmer water means a higher back-pressure and less turbine work. A 30 °C change in cooling water costs about 130 MWe with the same reactor heat. This is why plants produce less power in summer.

**Questions.** Using the steam tables, check that 2.5 kPa is the saturation pressure at 21 °C. Why does the Carnot limit fall as well?

### 3. Feedwater heaters (regeneration)

Step **Feedwater heaters** from 0 to 7, recording efficiency and feedwater temperature at each step.

![Measured in the PWR Operator Trainer at full power, all other settings at design](latex/figures/heaters-vs-efficiency.png)

**What it shows.** Bleeding steam to preheat feedwater means the steam generator adds heat at a higher average temperature. Feedwater temperature rises from 37 °C with no heaters to 253 °C with seven. Turbine work per kg falls (988 to 746 kJ/kg), but heat input falls faster (3,103 to 2,054 kJ/kg), so efficiency rises.

```latex
T_m = \frac{q_{in}}{s_{out} - s_{in}}, \qquad \eta_{ideal} = 1 - \frac{T_C}{T_m}
```

**Questions.** Why does each heater add less than the one before? Real plants stop at 6–7 heaters: what costs would set that limit?

### 4. Turbine isentropic efficiency (irreversibility)

Move **Isentropic efficiency** to 70 %, then to 93 % (or press Worn turbine).

| Turbine efficiency | Cycle efficiency | Exhaust quality | Output |
| --- | --- | --- | --- |
| 70 % | 29.7 % | 0.932 | 858 MWe |
| 85 % (design) | 35.6 % | 0.879 | 1,033 MWe |
| 93 % | 38.6 % | 0.851 | 1,122 MWe |

**What it shows.** Friction in the turbine generates entropy, so the expansion line on the T–s diagram leans to the right instead of dropping straight down. The surprise: a worse turbine leaves drier exhaust, because the energy lost to friction stays in the steam as heat.

```latex
\eta_T = \frac{h_{in} - h_{out}}{h_{in} - h_{out,s}}
```

### 5. Reheat and crossover pressure (steam quality)

Vary **Crossover (reheat) pressure** from 0.3 to 2.5 MPa, then switch the **Moisture separator reheater** off.

| Setting | Cycle efficiency | LP exhaust quality |
| --- | --- | --- |
| Reheat at 0.3 MPa | 34.3 % | 0.955 |
| Reheat at 1.0 MPa (design) | 35.6 % | 0.879 |
| Reheat at 2.5 MPa | 36.5 % | 0.814 |
| Reheater off | 36.8 % | 0.740 |

**What it shows.** In a PWR the reheater is mainly about protecting the turbine, not efficiency. Reheat to about 265 °C is barely hotter than the 285 °C main steam, so it hardly raises the average temperature of heat addition. What it does is keep the exhaust dry: without it, 26 % of the exhaust is water droplets that erode blades. The quality readout turns amber below 0.88 and red below 0.85.

**Model note.** The game does not charge an efficiency penalty for wet steam. In a real turbine each 1 % of moisture costs roughly 1 % of stage efficiency (the Baumann rule), so in practice the reheater pays for itself.

### 6. Condenser problems (heat exchangers and partial pressure)

Press each preset in turn: Fouled tubes, Air leak, and reduce **Circulating water pumps** to 1 of 3.

| Fault | Condenser pressure | Cycle efficiency | Output |
| --- | --- | --- | --- |
| None (design) | 5.8 kPa | 35.6 % | 1,033 MWe |
| Tubes 50 % clean | 9.0 kPa | 34.5 % | 999 MWe |
| 5 kPa air leak | 10.6 kPa | 34.0 % | 984 MWe |
| One cooling pump of three | 14.7 kPa | 32.9 % | 953 MWe |

**What it shows.** Fouling lowers the condenser's UA, and losing pumps lowers the cooling water flow, so steam must condense at a higher temperature to push the same heat out (effectiveness–NTU). Air is different: it does not condense, so by Dalton's law its partial pressure adds directly to the steam's.

```latex
\varepsilon = 1 - e^{-UA/C_{cw}}, \qquad T_{cond} = T_{cw,in} + \frac{\dot Q_{out}}{\varepsilon\, C_{cw}}, \qquad P_{cond} = P_{sat}(T_{cond}) + P_{air}
```

### 7. Pump work (why the Rankine cycle is easy to drive)

Drop **Feed pump efficiency** to 50 %. Pump work rises from 10.8 to 17.3 kJ/kg, but efficiency only falls from 35.6 % to 35.4 %.

**What it shows.** Pumping a liquid takes very little work because its specific volume is tiny (w = v ΔP). The back-work ratio is under 2 %. Gas-turbine (Brayton) cycles must compress a gas, and spend 40–60 % of their turbine work on the compressor.

### 8. The challenge: beat 40 %

The Efficiency Hunt mission asks for 40 % cycle efficiency with exhaust quality of at least 0.85. Combine what you learned: cold cooling water, a very good turbine, all seven heaters, a high reheat temperature, and a crossover pressure low enough to keep the exhaust dry. Several combinations work; for example 5 °C water, 93 % turbine efficiency, seven heaters and reheat at 0.5–0.7 MPa give about 41 % with quality 0.86–0.88.

**Question.** Even with perfect settings the cycle stays below about 43 %. What single change to the reactor itself would be needed to go higher? (The Reactor designer's "Break 40% efficiency" challenge explores this.)

## What each mission teaches

The missions are built around reactor operation, but nearly all of them turn on an energy, phase-change or safety idea from Part 1. Efficiency Hunt and Losing the Cold Side are pure thermodynamics; the others apply it under pressure.

| # | Mission | What it teaches | What to watch |
| --- | --- | --- | --- |
| 1 | Read the Plant | Energy flow through three loops; heat source, work output and heat sink | The P&ID colours and the heat path from core to condenser |
| 2 | First Criticality | Chain reaction and delayed neutrons; temperature as feedback | Startup rate, Tavg and reactor power settling together |
| 3 | Power Ascension | Energy balance between heat made and steam drawn; spinning up a rotor and synchronising to the grid | Turbine speed, steam dumps, Tavg against Tref |
| 4 | Pressure Discipline | Saturation and two-phase equilibrium; compressing a steam bubble (insurge) and expanding it (outsurge) | Pressurizer pressure and level when load drops and returns |
| 5 | Load Follow | Heat capacity and stored energy; steam pressure following the saturation temperature | Tavg against Tref, steam pressure, SG level |
| 6 | Loss of Feedwater | Mass and energy balance; decay heat; shrink and swell of a boiling mixture | SG level, core heat after the trip, Tavg |
| 7 | Reactor Coolant Pump Trip | Q = ṁcₚΔT (less flow means a larger temperature rise); boiling crisis (DNB); natural circulation | Core ΔT, DNBR, flow coastdown |
| 8 | Stuck-Open PORV | Saturation and subcooling margin; throttling steam; void formation; the Three Mile Island lesson | Tailpipe temperature, subcooling margin, misleading pressurizer level |
| 9 | Efficiency Hunt | The Rankine cycle, the Carnot limit, regeneration, reheat, condenser vacuum | Every Thermodynamics lab readout and the T–s diagram |
| 10 | Losing the Cold Side | The second law needs a cold reservoir; condenser heat transfer; saturation pressure | Condenser pressure against the 25 kPa trip, output |
| 11 | Dropped Rods | Temperature feedback holding power steady when rods cannot; boron control | Tavg, reactor power, boron |
| 12 | Stuck-Open Relief | Overcooling: venting steam lowers steam pressure and its saturation temperature, which cools the primary and adds reactivity | Steam pressure, Tavg, reactor power rising |
| 13 | Station Blackout | Natural circulation by buoyancy; decay heat; a steam-driven pump using the plant's own steam energy | Tavg falling and steadying, SG level |
| 14 | Single Failure | Redundancy: decay heat removal with one train out of two | Which pumps run, Tavg, SG level, the redundancy board |

A good order for a thermodynamics course is 1, 9, 10, 4, 7, 13: from the energy path, through the cycle and its cold side, to phase change and natural circulation. For the safety part of Part 1, play 6, 7, 8, 13 and 14.

## Tips for students and teachers

The game is most useful when learners read the matching part of Part 1, predict what will happen, test it, then explain the gap.

### For students

- **Start with the Guided tour.** It walks you through every part of the screen.
- **Predict before you move a slider.** Write down whether efficiency will rise or fall, and by roughly how much. Being wrong is where the learning happens.
- **Change one thing at a time** and press Reset to design between experiments, so each effect is measured on its own.
- **Let it settle.** The condenser and steam generators take 20–30 seconds to reach a new steady state. Use 5× speed to wait less.
- **Keep a table.** Record setting, condenser pressure, cycle efficiency, Carnot limit, exhaust quality and output for every run.
- **Check the game by hand.** Pick one state point, look up its properties in a steam table, and confirm the lab's numbers. Then confirm the first law: W\_t − W\_p = Q\_in − Q\_out.
- **Click components.** Every pump, valve and vessel opens the equations that govern it with live values, which links the numbers to the physics.
- **Use the Equations tab** to see every equation the game solves, explained in words, with current values.

### For teachers

- **Pre-lab:** assign Part 1's overview, the Guided tour and Mission 1 (Read the Plant) as homework.
- **In class:** run Experiments 1–3 together on a projector. Have students predict each result before you move the slider.
- **Lab report:** assign Experiments 4–7 in pairs, with a results table, one plot, and a paragraph explaining each trend using the first and second laws.
- **Assessment:** the Efficiency Hunt mission's 40 % challenge makes a good open-ended task; ask students to justify their settings, not just reach the number.
- **Extension:** the Reactor designer's "Break 40% efficiency" challenge shows why gas- and sodium-cooled reactors can run hotter cycles (see Reactor types compared in Part 1).

### Discussion questions

1. The reactor makes 3,000 MW of heat, yet only about 1,000 MW becomes electricity. Where does the rest go, and could any design avoid it?
2. Why does the same plant make over 100 MWe more on a cold winter day than on a hot summer day?
3. Bleeding steam out of the turbine reduces its work, yet raises efficiency. How can both be true?
4. Why does a less efficient turbine produce drier exhaust steam?
5. Why does the Rankine cycle need far less pump work than a gas-turbine cycle needs compressor work?
6. After the reactor shuts down, how can a pump driven by the plant's own steam keep the core cool?
7. Why does a PWR need two independent diesel generators, and what kind of event could still defeat both?

### Limits of the model

The game is a teaching model, not an engineering design tool. It treats steam entering the turbine as dry and saturated, uses one turbine efficiency for every stage, and does not charge an efficiency penalty for wet steam. Its numbers are realistic in size and direction, which is what learning needs, but a real plant's heat balance would differ by a few percent from both the game and the typical values in Part 1.

## Sources

- [Nuclear Power in the World Today](https://world-nuclear.org/information-library/current-and-future-generation/nuclear-power-in-the-world-today), World Nuclear Association, updated 10 December 2026
- [Nuclear power plants](https://www.eia.gov/energyexplained/nuclear/nuclear-power-plants.php), US Energy Information Administration, updated 21 August 2023
- [Nuclear Power is the Most Reliable Energy Source and It's Not Even Close](https://www.energy.gov/ne/articles/nuclear-power-most-reliable-energy-source-and-its-not-even-close), US Department of Energy, March 2021, updated July 2022
- [Life-cycle greenhouse gas emissions of energy sources](https://en.wikipedia.org/wiki/Life-cycle_greenhouse_gas_emissions_of_energy_sources), Wikipedia, tabulating IPCC AR5 (2014) and UNECE (2021)

Physics and engineering figures elsewhere in this report (fission energy, temperatures, pressures, core sizes, decay heat) are standard textbook values and are approximate; real plants vary by design.

Figures in Part 2 come from running the PWR Operator Trainer itself at full power with design settings.
