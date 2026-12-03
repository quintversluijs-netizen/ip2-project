# NB 2: Brownian motion

```python
import numpy as np
import matplotlib.pyplot as plt
```

```{warning}
Vergeet niet naar main te gaan, te pullen, een nieuwe branch te maken vanaf main en daarin verder te werken!
```


## Recap en uitbreiding

Je hebt al gezien hoe je een botsend deeltjesmodel maakt. Je startte toen met 1 of 2 deeltjes en kan dit uitbreiden naar ~100 deeltjes. Daarbij is het logisch om gebruik te maken van classes.

Voor het maken van een simulatie van gasmoleculen in een gesloten volume zal je logischerwijs de volgende stappen doorlopen:
1. bepalen van initiële condities
2. definiëren van de deeltjes
3. definiëren van volume met randvoorwaarden
4. simulaties bestaande uit:
    - bepaling van positie van deeltjes
    - controleren op onderlinge botsingen 
    - controleren op botsingen met wanden
    - aanpassen van eigenschappen zoals totaal volume of temperatuur
    - opslaan van gegevens
    
```{note}
Alhoewel het interessant is om steeds een animatie te maken van de beweging van de deeltjes, vraagt dit veel rekentijd. Je kan ook regelmatig een plot maken om te controleren of het programma werkt zoals je verwacht.
```

<!-- #region -->
### De initiële condities

In onze simulatie gaan we uit van een aantal aannames. Bij deze aannames wil je dat de simulatie een voorspellende waarde heeft voor een reëel systeem, maar ook dat de benodigde rekenkracht voor het uitvoeren van de simulatie op te brengen is. We kiezen daarom voor de volgende condities:

- Onze model heeft een beperkt en constant aantal deeltjes.
- We maken gebruik van een 2D simulatie.
- De deeltjes voelen geen onderlinge kracht en ondergaan alleen elastische botsingen.
- (tijdens simuleren) De tijdstap is voldoende klein. (d.w.z. de afgelegde weg $v_0*dt$ is klein in vergelijking met de diameter van de deeltjes, zodat we geen botsingen missen)

Hieronder geven we een aantal constanten voor onze code. Om de simulatie straks te kunnen interpreteren, vergelijken we deze eerst met een realistische situatie:

```{exercise} Lucht in een fietsband
:label: ex-recap-1

Als model gaan we uit van een deel van het volume van een fietsband die onder een druk van 10 bar staat. Laat zien dat het gemiddelde volume $V_{molecuul}$ ongeveer overeenkomt met een kubus met ribben van $1.6 \; \mathrm{nm}$ is. Het antwoord gebruik je zo direct in de code hieronder. 
```

```{solution} ex-recap-1
Voor één molecuul geldt de ideale gaswet:

V_molecuul = k_B × T / p

Met k_B = 1.380649×10⁻²³ J/K, T = 293 K en p = 10⁶ Pa:

V_molecuul = (1.380649×10⁻²³ × 293) / 10⁶
           = 4.05×10⁻²⁷ m³

De ribbe a van een kubus met hetzelfde volume voldoet aan:

a³ = V_molecuul

Dus:

a = (4.05×10⁻²⁷)^(1/3)
  = 1.59×10⁻⁹ m
  ≈ 1.6 nm

Het gemiddelde volume per molecuul komt dus overeen met een kubus met ribben van ongeveer 1.6 nm.
```

De simulatie die we gaan maken bevat maar twee dimensies. We kunnen het oppervlak per deeltje in deze simulatie daarom kiezen als het zojuist berekende $V_\text{molecuul}^{2/3}$.

Voor de gemiddelde snelheid, $v$, van een molecuul geldt dat

$$
    \frac{1}{2}m\left< v^2\right> = \frac{f}{2} k_B T.
$$

Hierbij is $m$ de massa van het deeltje, $f$ het aantal dimensies, $k_B$ de constante van Boltzmann en $T$ de temperatuur.

```{exercise} Snelheid van een gasmolecuul
:label: ex-recap-2
Laat zien dat de snelheid van een gasmolecuul bij kamertemperatuur in twee dimensies ongeveer $4\cdot 10^2 \, \mathrm{m/s}$ is.
Ook deze heb je hierna nodig.
```

```{solution} ex-recap-2
Voor een tweedimensionale simulatie geldt:

(1/2)m⟨v²⟩ = (f/2)k_BT

met f = 2. Hieruit volgt:

v = √(2k_BT/m)

Voor een luchtmolecuul nemen we m ≈ 4.8×10⁻²⁶ kg. Bij kamertemperatuur T = 293 K:

v = √((2·1.380649×10⁻²³·293)/(4.8×10⁻²⁶))
  ≈ 4.1×10² m/s

Dus:

v ≈ 4×10² m/s = 400 m/s.
```

```{exercise} Radius
:label: ex-recap-3
In de python cell hieronder staan enkele waarden gegeven. Het aantal deeltjes $N=40$ is beperkt, dit om de rekentijd van het model te beperken. 
```

```{solution} ex-recap-3
Het gemiddelde volume per molecuul komt overeen met een kubus met ribbe 1.6 nm. Omdat de simulatie tweedimensionaal is, nemen we het oppervlak per molecuul als:

A = (1.6 × 10⁻⁹)² = 2.56 × 10⁻¹⁸ m²

We modelleren een molecuul als een cirkel. De straal volgt dan uit:

A = πr²

r = √(A/π)

r = √((2.56 × 10⁻¹⁸)/π)

r ≈ 9.0 × 10⁻¹⁰ m

Dus de straal van een molecuul is ongeveer:

r ≈ 0.9 nm.
```

```{exercise} DT
:label: ex-recap-4
Bekijk de waarde van `DT`. Hoe zorgt deze waaarde ervoor dat het onwaarschijnlijk is dat een botsing gemist wordt? Zet in het groene commentaar bij elke constante in welk eenheid deze wordt weergegeven.

Δx = V_0 · DT
    = V_0 · (0.1 · RADIUS / V_0)
    = 0.1 · RADIUS

Een deeltje verplaatst zich tijdens één tijdstap dus slechts 10% van zijn straal. Daardoor is de afgelegde afstand veel kleiner dan de grootte van een deeltje en is de kans klein dat twee deeltjes tussen twee tijdstappen door botsen zonder dat de simulatie dit registreert.
```

Onze simulatie modelleert dus een klein systeem zonder rekening te houden met de kracht tussen de luchtmoleculen. Je zult zien dat we toch al behoorlijk wat van de processor vragen om deze berekeningen te doen. Om een meer realistische modelsimulatie te maken is daarom een serieuze uitdaging, die veel wiskunde en programmeerervaring vraagt. Op dit ogenblik wordt dit bijvoorbeeld gevraagd bij een van de eerste opdrachten van het vak 'Computational Physics' van de master Applied Physics. 
<!-- #endregion -->

```python tags=["NB2_init"] editable=true slideshow={"slide_type": ""}
BOX_SIZE_0 = 10                # Hoogte en lengte startvolume, lengte-eenheid
N = 40                         # Aantal deeltjes, aantal deeltjes (-)
V_0 = 1                        # Startsnelheid van deeltjes, lengte-eenheid per tijdseenheid
RADIUS = 0.3                   # Straal van moleculen, lengte-eenheid
DT = 0.1 * RADIUS / V_0        # Tijdstap om geen botsing te missen, tijdseenheid
```

### Particle class
Ons `ParticleClass` definieert van een deeltje de massa $m$, snelheid $v$, positie $r$, en straal $R$. De positie moet per tijdstap bepaald worden. 

Nieuw aan `ParticleClass` zijn twee properties, nl. `momentum` en `kin_energy`. Een property is eigenlijk een variabele die samenhangt met de waarde van andere variabelen binnen de klasse. Om de interne consistentie te bewaren moet je de juiste waarde van deze variabele dus telkens afleiden en dat doe je met een functie. Zo geeft `kin_energy` de kinetische energie terug van het deeltje door die af te leiden van de variabelen `m` en `v`.

Buiten `ParticleClass` voegen we twee functies toe, die je ook al hebt gezien. De eerste heet `collide_detection` en detecteert of twee deeltjes onderling overlappen en dus botsen. De tweede heet `particle_collision` en berekent de nieuwe snelheden van de twee deeltjes ten gevolge van hun botsing.

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
# Maken van de class
class ParticleClass:
    def __init__(self, m, v, r, R):
        """ maakt een deeltje (constructor) """
        self.m = m                         
        self.v = np.array(v, dtype=float)  
        self.r = np.array(r, dtype=float)  
        self.R = R

    def update_position(self):
        """ verandert positie voor één tijdstap """
        self.r += self.v * DT 
            
    @property
    def momentum(self):
        return self.m * self.v
    
    @property
    def kin_energy(self):
        return 1/2 * self.m * np.dot(self.v, self.v)
    
def collide_detection(p1: ParticleClass, p2: ParticleClass) -> bool:
    """ Geeft TRUE als de deeltjes overlappen """
    dx = p1.r[0]-p2.r[0]
    dy = p1.r[1]-p2.r[1]
    rr = p1.R + p2.R
    return  dx**2+dy**2 < rr**2 
    #Note: np.linalg.norm(p1.r - p2.r) < (p1.R + p2.R) had ook gekund, maar is veel langzamer. Controleer zelf!

def particle_collision(p1: ParticleClass, p2: ParticleClass):
    """ past snelheden aan uitgaande van overlap """
    m1, m2 = p1.m, p2.m
    delta_r = p1.r - p2.r
    delta_v = p1.v - p2.v
    dot_product = np.dot(delta_r, delta_v)

    # Als deeltjes van elkaar weg bewegen dan geen botsing
    if dot_product >= 0: # '='-teken voorkomt ook problemen als delta_r == \vec{0}
        return
        
    distance_squared = np.dot(delta_r, delta_r) 
    # Botsing oplossen volgens elastische botsing in 2D
    p1.v -= 2 * m2 / (m1 + m2) * dot_product / distance_squared * delta_r
    p2.v += 2 * m1 / (m1 + m2) * dot_product / distance_squared * delta_r
```

### Volume en randvoorwaarden

Voor het volume maken we gebruik van het oppervlak van een `pyplot`, net zoals we dat in de vorige werkbladen gedaan hebben. Daar is op dit ogenblik niets anders voor nodig dan een functie die de deeltjes laat botsen met de wanden.

Je hebt hiervoor al een voorbeeld van gezien, maar hieronder gebruiken we een andere vorm. Als je code ontwikkelt is het zaak om regelmatig en structureel te controleren of je code klopt. Het maakt daarbij niet uit of de code door jezelf is gemaakt, door een ander (zoals de docent) is aangeboden of van een generatieve AI komt. Hoe langer je code toevoegt zonder een controle uit te voeren hoe groter de kans is dat je fout op fout stapelt en niet meer kan traceren wat er precies mis is. 

We maken gebruik van een truc die in veel simulaties wordt gebruikt: we maken gebruik van periodieke randvoorwaarden. In dit geval wil dit zeggen dat een deeltje dat botst met de wand aan de ene kant van het volume, aan de andere kant verschijnt met exact dezelfde snelheid. Op deze manier verandert de snelheid van een deeltje niet bij het botsen met de wand en blijven alle behoudswetten gelden. Die behoudswetten kunnen we straks goed controleren.

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def box_collision(particle: ParticleClass):
    ''' botsing met wanden geeft periodieke randvoorwaarden '''
    for i in range(2):
        if particle.r[i] > BOX_SIZE_0 / 2:
            particle.r[i] -= BOX_SIZE_0 
        elif particle.r[i] < -BOX_SIZE_0 / 2:
            particle.r[i] += BOX_SIZE_0
```

### Maken van de simulatie

Nu dat we alle benodigde functies hebben, kunnen we ze in de juiste structuur zetten om de simulatie uit te voeren.


#### Bepaling positie deeltjes

Eerst moeten we alle deeltjes aanmaken en de startwaardes van hun variabelen invoeren:


```{exercise}
:label: ex-recap-5
Leg uit dat d.m.v. onderstaande code de deeltjes allemaal dezelfde snelheid hebben en uniform verdeeld zijn over de box.
```

```{solution} ex-recap-5
voor de x snelhied kiest de functie een posifieve of negatieve snelhied met dezelfde grootheid en voor de y snelheid kiest hij -1 of 1, die hebben ook dezelfde grootheid. 

De beginpositie van elk deeltje wordt bepaald met np.random.uniform(), waarbij zowel de x als y coördinaat willekeurig worden gekozen binnen de grenzen van de box. Omdat elke positie binnen dit gebied even waarschijnlijk is, zijn de deeltjes uniform verdeeld over de beschikbare ruimte van de box. Bovendien wordt rekening gehouden met de straal van de deeltjes (RADIUS), zodat geen enkel deeltje buiten de box wordt geplaatst.
### YOUR CODE HERE ###
```

```python tags=["NB2_init"] editable=true slideshow={"slide_type": ""}
def create_particles(particles):
    ''' Leegmaken en opnieuw aanmaken van deeltjes '''
    particles.clear
    for i in range(N):
        vx = np.random.uniform(-V_0, V_0)
        vy = np.random.choice([-1, 1]) * np.sqrt(V_0**2 - vx**2)        
        pos = np.random.uniform(-BOX_SIZE_0/2 + RADIUS, BOX_SIZE_0/2 - RADIUS, 2)
        particles.append(ParticleClass(m=1.0, v=[vx, vy], r=pos, R=RADIUS))
```

#### Controleren op onderlinge botsingen

Om de botsingen van alle deeltjes goed te verwerken moeten we controleren welke paren deeltjes met elkaar moeten botsen en deze botsingen één keer uitvoeren. 


```{exercise}
:label: ex-recap-6
Leg uit hoe er in onderstaande code wordt voorkomen dat de botsing tussen twee deeltjes dubbel wordt uitgevoerd.
```

```{solution} ex-recap-6
De binnenste lus begint bij i+1, waardoor elk paar deeltjes maar één keer wordt gecontroleerd. Zo wordt een botsing tussen twee deeltjes niet dubbel uitgevoerd als (i,j) en (j,i).
### YOUR CODE HERE ###
```

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def handle_collisions(particles):
    """ alle onderlinge botsingen afhandelen voor deeltjes in lijst """
    num_particles = len(particles)
    for i in range(num_particles):
        for j in range(i+1, num_particles):
            if collide_detection(particles[i], particles[j]):
                particle_collision(particles[i], particles[j])
```

#### Controleren op botsingen met wanden

Voor het bepalen of deeltjes botsen met de wanden maken we gebruik van de functie die we net hebben aangepast.

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def handle_walls(particles):
    ''' botsing met wanden controleren voor alle deeltjes in volume '''
    for p in particles:
        box_collision(p)
```

#### Integreren in tijdstap

Nu moeten we alle functies op de juiste manier combineren om de simulatie een tijdstap te laten maken:

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def take_time_step(particles):
    for p in particles:
        p.update_position()
        
    handle_collisions(particles)
    handle_walls(particles)  

```

### Uitvoeren simulatie en tonen resultaat

Zoals aangegeven, kunnen we een animatie maken van de positie en snelheid als functie van de tijd, maar we kunnen ook het eindresultaat tonen en interpreteren:

```python
particles = []
create_particles(particles)
for i in range(100):
    take_time_step(particles)

plt.figure()
plt.xlabel('x')
plt.ylabel('y')
plt.gca().set_aspect('equal')
plt.xlim(-BOX_SIZE_0/2, BOX_SIZE_0/2)
plt.ylim(-BOX_SIZE_0/2, BOX_SIZE_0/2)

for p in particles:
    plt.plot(p.r[0], p.r[1], 'k.', ms=25)
    plt.arrow(p.r[0], p.r[1], p.v[0], p.v[1], 
              head_width=0.05, head_length=0.1, color='red')
plt.show()
```

### Toevoegen animatie

Zoals gezegd: het kost veel meer rekenkracht om een animatie te maken over de tijd. Soms kan het wel helpen om te zien of de simulatie aan alle verwachtingen voldoet. 

```python
from matplotlib.animation import FuncAnimation
from IPython.display import HTML

fig, ax = plt.subplots()
ax.set_xlabel('x')
ax.set_ylabel('y')
ax.set_xlim(-BOX_SIZE_0/2, BOX_SIZE_0/2)
ax.set_ylim(-BOX_SIZE_0/2, BOX_SIZE_0/2)
ax.set_aspect('equal')
dot, = ax.plot([], [], 'ro', ms=13);

def init():
    dot.set_data([], [])
    return dot,

def update(frame):
    take_time_step(particles)
    dot.set_data([p.r[0] for p in particles], [p.r[1] for p in particles])
    return dot,

ani = FuncAnimation(fig, update, frames=100, init_func=init, blit=True, interval=50)
HTML(ani.to_jshtml())
```

### Controle code

Om te controleren of onze code werkt passen we nu de code aan.

```{exercise}
:label: ex-recap-7
Voeg aan de simulatie een regel toe die voor elke tijdstap bepaalt wat de totale kinetische energie is voor alle deeltjes en neem deze waarde op in een array die bij elke tijdstap met één element groeit in lengte. Maak vervolgens een plot van de totale kinetische energie als functie van de tijd gedurende een simulatie van 100 tijdstappen.
```

```python tags=["NB2_ex7"]
# plotten van kinetische energie als functie van tijd

particles = []
energy_tot = []
create_particles(particles)
for i in range(100):
    take_time_step(particles)
    # voeg de som van de kinetische energie in deze stap toe aan energy_tot 
    energy_tot.append(sum(p.kin_energy for p in particles))
    

# plot de figuur van de kinetische energie als functie van de tijd. 
plt.plot(energy_tot)
plt.xlabel("Tijdstap")
plt.ylabel("Totale kinetische energie")
plt.show()

gem = np.mean(energy_tot)

plt.plot(np.array(energy_tot) - gem)
plt.ylim(-1e-13, 1e-13)  # pas deze schaal aan
plt.xlabel("Tijdstap")
plt.ylabel("Afwijking van gemiddelde energie")
plt.show()

```

```{exercise} 
:label: ex-recap-8
Als je heel nauwkeurig naar de waarde voor de totale kinetische energie kijkt, dan varieert deze toch. Zoom hiervoor goed in op de as voor de energie. Op welke energieschaal gebeurt dit en is de oorzaak?
```

```{solution} ex-recap-8
De variaties treden op een zeer kleine energieschaal 10^-15 van de totale energie. Ze worden veroorzaakt door numerieke afrondingsfouten in de computerberekeningens.
### YOUR CODE HERE ###
```

<!-- #region -->
Voor simulaties waarbij de kans op botsingen heel groot is (richting vloeistof), is er een handige methode om de snelheid van je simulatie op te voeren.
In onderstaande code wordt daar een voorbeeld van gegeven.

```{code} python
def handle_collisions(particles):
    ignore_list = []
    for i, p1 in enumerate(particles):
        if p1 in ignore_list:
            continue
        for j, p2 in enumerate(particles):
            if p1 is p2:
                continue                
            if collide_detection(particles[i], particles[j]):
                particle_collision(particles[i], particles[j])
                ignore_list.append(p2)
```

```{exercise} Controleren van beperkingen 🌶 
:label: ex-recap-10

Leg uit wat deze code precies doet. 

Maak een script waarbij twee deeltjes met dezelfde (absolute) snelheid op een derde deeltje afbewegen en tegelijk zouden botsen.
- Laat zien dat 'slechts' twee deeltjes een interactie met elkaar aan gaan.
- Leg uit waarom dat een acceptabele benadering is wanneer je veel deeltjes botsingen per tijdseenheid hebt.
- Voor wie een uitdaging wil: maak een grafiek met het aantal botsingen per tijdseenheid. Dit om bovenstaande benadering verder te verantwoorden.
```

antwoord:
Om de simulatie sneller te maken wordt een ignore_list gebruikt. Zodra twee deeltjes botsen, wordt één van de deeltjes aan deze lijst toegevoegd. Hierdoor kan elk deeltje per tijdstap maar één botsing ondergaan. en als een deeltje in demlijst ignore_list staat wordt hij overgeslagen.

Bij een test met drie gelijktijdig botsende deeltjes bleek dat slechts één botsing wordt verwerkt. De andere botsing wordt overgeslagen doordat een van de deeltjes al in de ignore_list staat.

Deze benadering is acceptabel omdat drievoudige botsingen zeer zeldzaam zijn ten opzichte van het grote aantal normale botsingen. Daardoor blijft de invloed op de simulatieresultaten klein, terwijl de rekentijd afneemt.

particles = []

# links bewegend deeltje
particles.append(ParticleClass( m=1, v=[1, 0], r=[-0.4, 0], R=0.3))

# middelste stilstaande deeltje
particles.append(ParticleClass( m=1, v=[0, 0], r=[0, 0], R=0.3))

# rechts bewegend deeltje
particles.append(ParticleClass( m=1, v=[-1, 0], r=[0.4, 0],  R=0.3))

print("Snelheden vóór botsing:")
for i, p in enumerate(particles):
    print(i, p.v)

handle_collisions(particles)

print("\nSnelheden na botsing:")
for i, p in enumerate(particles):
    print(i, p.v)


collision_history = []

for step in range(100):

    collisions = 0

    for p in particles:
        p.update_position()

    num_particles = len(particles)

    for i in range(num_particles):
        for j in range(i + 1, num_particles):

            if collide_detection(particles[i], particles[j]):
                particle_collision(particles[i], particles[j])
                collisions += 1

    collision_history.append(collisions)

plt.plot(collision_history)
plt.xlabel("Tijdstap")
plt.ylabel("Aantal botsingen")
plt.show()
<!-- #endregion -->

````{tip} Nog sneller
Er is een manier om je script nog sneller te maken. 
Die methode gaat wel voorbij aan wat we verwachten van eerstejaars, maar het idee is de moeite waard om te bekijken.
Bij $N$ deeltjes zou je $\frac{N(N-1)}{2}$ mogelijke botsingen moeten bekijken. 
Door gebruik te maken van een ignore list maak je die mogelijk aantal botsingen al een stuk minder.
Maar je zou ook er van uit kunnen gaan dat botsingen slechts plaats vinden met deeltjes die in de buurt zijn.
Als je een grid maakt en elk deeltje in een grid zet, hoeft elk deeltje slechts in de naastgelegen velden te "kijken" of daar een deeltje aanwezig is waarmee een botsing kan plaats vinden.

In onderstaande figuur is dat weergegeven. 
Het lichtrode deeltje heeft potentieel maar negen mogelijke botsingen. 
Dat script kan verder geoptimaliseerd worden door van links naar rechts per grid te lopen, dan hoeven zelfs niet alle velden bekeken te worden.

```{figure} ../figures/grid.png
:width: 50%
```

````


In de volgende notebooks maken we veelal gebruik van numpy functies.
In sommige gevallen is dat sneller, maar lang niet altijd.
Het is good-practice om na te gaan wat sneller is.
Aan de andere kant moet de tekst ook leesbaar blijven...

Als onderdeel om excellent te scoren verwachten we dat je een aantal checks tussendoor doet om code sneller te maken.
In onderstaande testcode, gemaakt door Josh Sleijfer wordt een van die functies getest.
Wat blijkt?
Voor "kleine" vectoren is het sneller om geen gebruik te maken van Numpy maar voor grotere vectoren wel!

```{code} python
import numpy as np
import time

L = 2                # lengte van de vector
repeats = 1_000_000  # aantal herhalingen

rnd_vec1 = np.random.rand(L, repeats)
 
# test numpy dot product
t0 = time.perf_counter()
for vec1 in rnd_vec1.T:
    dot = np.dot(vec1, vec1)
t1 = time.perf_counter()

print(f"Numpy: Time taken for {repeats} dot products of length {L}: {t1 - t0:.4f} seconds")

# test no numpy dot product 
t0 = time.perf_counter()
for vec1 in rnd_vec1.T:
    dot = vec1[0] * vec1[0] + vec1[1] * vec1[1] # + vec1[2] * vec1[2] + vec1[3] * vec1[3] # don't forget to adjust!
t1 = time.perf_counter()

print(f"No Numpy: Time taken for {repeats} dot products of length {L}: {t1 - t0:.4f} seconds")

# test fully vectorized 
t0 = time.perf_counter()
dot = np.sum(rnd_vec1[0] * rnd_vec1[0] + rnd_vec1[1] * rnd_vec1[1])
t1 = time.perf_counter()
print(f"Fully vectorized: Time taken for {repeats} dot products of length {L}: {t1 - t0:.4f} seconds")

```



## Brownian motion

Een van de bekendste voorbeelden van botsende deeltjes in de natuur is Brownian motion.
Fijn gemalen pollen in water lijken te dansen in willekeurige richting.
Dit komt doordat de pollen worden geraakt door watermoleculen die in alle richtingen bewegen.
Omdat de pollen veel zwaarder zijn dan watermoleculen, dus de beweging van de pollen is veel langzamer en minder "intens" dan die van de watermoleculen.
Dit proces van willekeurige beweging door botsingen met kleinere deeltjes wordt Brownian motion genoemd en kunnen we simuleren op basis van ons (premature) botsingsmodel.
Daarbij kunnen we ook gebruik maken van de zojuist geleerde manier van tracking van deeltjes, waarbij we een zowel het zware bolletjes als een enkel deeltje kunnen volgen.

Let op!
We bestuderen hier nog geen thermische effecten, deze opdrachten zijn met name bedoeld om beter te begrijpen hoe het botsingsmodel in elkaar zit.

Voor een theoretische achtergrond over Brownian motion, verwijzen we naar de [Feynman lectures on Physics](https://www.feynmanlectures.caltech.edu/I_41.html).

```{warning}
In dit notebook zitten delen waar ruimte is om code toe te voegen, maar waarbij je denkt... waarom dan?
In een latere opdracht moet je terug naar die cell en de juiste code toevoegen.
```

```python
import numpy as np
import matplotlib.pyplot as plt
```

```python tags=["NB2_init"]
# Maken van de ParticleClass

class ParticleClass:
    # Het maken van het deeltje
    def __init__(self, m, v, r, R, c):
        self.m = m                         
        self.v = np.array(v, dtype=float)  
        self.r = np.array(r, dtype=float)  
        self.R = R  
        self.c = c

    # Het updaten van de positie, eventueel met zwaartekracht
    def update_position(self):
        self.r += self.v * dt #+ 1/2 * a * dt**2  
              
    # Harde wand
    def boxcollision(self):
        if abs(self.r[0]) + self.R > Box_length: 
            self.v[0] = -self.v[0]                                  # Omdraaien van de snelheid
            self.r[0] = np.sign(self.r[0]) * (Box_length - self.R)  # Zet terug net binnen box                 
        if abs(self.r[1]) + self.R > Box_length: 
            self.v[1] = -self.v[1]     
            self.r[1] = np.sign(self.r[1]) * (Box_length - self.R) 
            
    @property
    def momentum(self):
        return self.m * self.v
    
    @property
    def kin_energy(self):
        return 1/2 * self.m * np.dot(self.v, self.v)
```

```python tags=["NB2_init"]
# Aanmaken van de randvoorwaarden en initiele condities
Box_size_0 = 10
Box_length_0 = Box_size_0/2
Box_length = Box_length_0     # De grootte van de box kan wijzigen!

# Particles
dt = 0.1
particles = []
N = 40
v_0 = 1

dt = 0.04

# Aanmaken van deeltjes
for i in range(N-1):
    vx = np.random.uniform(-v_0,v_0)
    vy = np.random.choice([-1, 1])*np.sqrt(v_0**2-vx**2)        
    pos = Box_length_0*np.random.uniform(-1,1,2)
    particles.append(ParticleClass(m=1.0, v=[vx, vy], r = pos, R=.5,c='blue')) 
    
# maak een zwaar deeltje en voeg toe aan lijst particles (Brownian particle): massa = 20, startsnelheid = 0, positie = midden van de box, kleur = rood
particles.append(ParticleClass(m=20.0, v=[0, 0], r = [0, 0], R=.5,c='red')) 

```

```{exercise} Brownian motion
:label: ex-brownian-1

Leg uit wat er in de laatste regel van bovenstaande script gebeurt.
Voeg voor deze regel goede metadata toe.
```

```{solution} ex-brownian-1
Met deze regel wordt een extra deeltje toegevoegd aan de lijst particles. Dit deeltje heeft een massa van 20, wat veel groter is dan de massa van de andere deeltjes (m=1). De beginsnelheid is nul en het deeltje wordt in het midden van de box geplaatst. De kleur wordt op rood gezet zodat hij gied opvalt tussen de andere deeltjes.

Door zijn grotere massa zal dit deeltje minder sterk van snelheid veranderen bij botsingen. Het rode deeltje stelt daardoor een groot pollen- of stofdeeltje voor, terwijl de blauwe deeltjes de omringende gasmoleculen voorstellen. De willekeurige botsingen van de lichte deeltjes veroorzaken uiteindelijk de Brownse beweging van het zware rode deeltje.
```


Er is een doos vol met deeltjes op willekeurige positie aangemaakt.
We willen kijken waar de deeltjes zijn terechtgekomen.
Hieronder staat dit weergegeven. 



```python
# Inspecteren van beginsituatie
plt.figure()

plt.xlabel('x')
plt.ylabel('y')

plt.xlim(-Box_length_0,Box_length_0)
plt.ylim(-Box_length_0,Box_length_0)


for particle, particle_object in enumerate(particles):
    plt.plot(particle_object.r[0],particle_object.r[1],color=particle_object.c,marker='.')
    plt.arrow(particle_object.r[0],particle_object.r[1], 
              particle_object.v[0],particle_object.v[1], 
              head_width=0.05, head_length=0.1, color='red')
plt.show()

```

```{exercise} 
:label: ex-brownian-2

Er staat ook code met comments ervoor, wat doet deze code? 
Check je antwoord door de comments weg te halen.
Hoe wordt er voor gezorgd dat de snelheid van elk deeltje gelijk is?
```

```{solution} ex-brownian-2
De code maakt voor elk deeltje een willekeurige snelheid en positie aan. De x-component van de snelheid wordt willekeurig gekozen tussen -v_0 en v_0. Vervolgens wordt de y-component berekend met

vy=±sqrt(v0**2−vx**2).

Hierdoor geldt altijd:

vx**2+vy**2=v_0**2.

De grootte van de snelheid is dus voor elk deeltje gelijk aan

v=sqrt(vx**2+vy**2=v0).

De richting van de snelheid is willekeurig, maar alle deeltjes hebben dezelfde snelheid. De beginposities worden met np.random.uniform() willekeurig binnen de box gekozen, waardoor de deeltjes uniform over de box verdeeld zijn.
```

We gaan nu de functies van de simulatie weer aanroepen:

```python
# Het bepalen of er een botsing plaats vindt
def collide_detection(self, other):
    dx = self.r[0] - other.r[0]
    dy = self.r[1] - other.r[1]
    rr = self.R + other.R
    return  dx**2+dy**2 < rr**2 
        
def particle_collision(p1: ParticleClass, p2: ParticleClass):
    """ past snelheden aan uitgaande van overlap """
    m1, m2 = p1.m, p2.m
    delta_r = p1.r - p2.r
    delta_v = p1.v - p2.v
    dot_product = np.dot(delta_r, delta_v)
    
    # Als deeltjes van elkaar weg bewegen dan geen botsing
    if dot_product >= 0: # '='-teken voorkomt ook problemen als delta_r == \vec{0}
        return
    
    distance_squared = np.dot(delta_r, delta_r) 
    # Botsing oplossen volgens elastische botsing in 2D
    p1.v -= 2 * m2 / (m1 + m2) * dot_product / distance_squared * delta_r
    p2.v += 2 * m1 / (m1 + m2) * dot_product / distance_squared * delta_r

def handle_collisions(particles):
    collisions = 0
    """ alle onderlinge botsingen afhandelen voor deeltjes in lijst """
    num_particles = len(particles)
    for i in range(num_particles):
        for j in range(i+1, num_particles):
            if collide_detection(particles[i], particles[j]):
                particle_collision(particles[i], particles[j])
                collisions += 1

def handle_collisions(particles):
    collisions = 0

    num_particles = len(particles)

    for i in range(num_particles):
        for j in range(i + 1, num_particles):

            p1 = particles[i]
            p2 = particles[j]

            if collide_detection(p1, p2):

                # Alleen tellen als ze naar elkaar toe bewegen
                delta_r = p1.r - p2.r
                delta_v = p1.v - p2.v

                if np.dot(delta_r, delta_v) < 0:
                    collisions += 1

                particle_collision(p1, p2)

    return collisions
```

In onderstaande code geven we de code voor de simulatie en volgen we de positie van het zware deeltje. 

```python
# tracken van het zware deeltje
track_x = []
track_y = []

# tracken van een licht deeltje (bijvoorbeeld particles[0])
track_x2 = []
track_y2 = []

collision_history = []

for step in range(400):

    # positie van licht deeltje opslaan
    track_x2.append(particles[0].r[0])
    track_y2.append(particles[0].r[1])
    
    for p in particles:
        p.update_position()
        p.boxcollision()

    n_collisions = handle_collisions(particles)

    collision_history.append(n_collisions)

    track_x.append(particles[N-1].r[0])
    track_y.append(particles[N-1].r[1])

    
plt.figure()

# spoor zwaar deeltje
plt.plot(track_x, track_y, 'r', label='Zwaar deeltje')

# spoor licht deeltje
plt.plot(track_x2, track_y2, 'b', label='Licht deeltje')

plt.xlabel('x')
plt.ylabel('y')
plt.legend()
plt.axis('equal')

plt.show()
```

```python editable=true slideshow={"slide_type": ""} tags=["remove-input", "remove-output"]
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from IPython.display import HTML
from matplotlib.animation import FFMpegWriter


# ---- tracking arrays ----
track_x, track_y = [], []          # zwaar deeltje (bijv. particles[N-1])
track_x2, track_y2 = [], []        # tweede deeltje (bijv. particles[0])
botsingen = []

# ---- figure setup ----
fig, ax = plt.subplots()
ax.set_xlabel('x')
ax.set_ylabel('y')
ax.set_xlim(-Box_size_0/2, Box_size_0/2)
ax.set_ylim(-Box_size_0/2, Box_size_0/2)
ax.set_aspect('equal')

# alle deeltjes als rode punten
dots, = ax.plot([], [], 'ro', ms=18)

# de twee deeltjes extra benadrukken
heavy_dot, = ax.plot([], [], 'ko', ms=20)   # zwaar
light_dot, = ax.plot([], [], 'bo', ms=18)   # tweede (blauw)

# ---- NIEUW: lijnen voor de paden ----
heavy_path, = ax.plot([], [], 'k-', lw=1, alpha=0.8)
light_path, = ax.plot([], [], 'b-', lw=1, alpha=0.8)

def init():
    dots.set_data([], [])
    heavy_dot.set_data([], [])
    light_dot.set_data([], [])
    heavy_path.set_data([], [])
    light_path.set_data([], [])
    return dots, heavy_dot, light_dot, heavy_path, light_path

def update(frame):
    counter = 0

    for p in particles:
        p.update_position()
        p.boxcollision()

    handle_collisions(particles)

    botsingen.append(counter)

    # ---- track punten ----
    track_x.append(particles[N-1].r[0])
    track_y.append(particles[N-1].r[1])

    track_x2.append(particles[0].r[0])
    track_y2.append(particles[0].r[1])

    # ---- update alle deeltjes ----
    xs = [p.r[0] for p in particles]
    ys = [p.r[1] for p in particles]
    dots.set_data(xs, ys)

    # ---- update de 2 highlights ----
    heavy_dot.set_data([track_x[-1]], [track_y[-1]])
    light_dot.set_data([track_x2[-1]], [track_y2[-1]])

    # ---- NIEUW: update de paden ----
    heavy_path.set_data(track_x, track_y)
    light_path.set_data(track_x2, track_y2)

    return dots, heavy_dot, light_dot, heavy_path, light_path

ani = FuncAnimation(fig, update, frames=400, init_func=init, blit=True, interval=50)
HTML(ani.to_jshtml())


# writer = FFMpegWriter(
#     fps=30,
#     metadata=dict(artist='Jij'),
#     bitrate=5000
# )

# ani.save("deeltjes_hd.mp4", writer=writer, dpi=200)
ani.save("deeltjes.gif", writer="pillow", fps=20)
```

```{exercise} Brownian motion in beeld
:label: ex-brownian-3
- Draai de simulatie een keer en bestudeer de output.
- Voeg zelf een tweede tracking toe van een licht deeltje en verbeter de plot.
- Wat zijn overeenkomsten en verschillen tussen de beweging van de twee deeltjes?
- Wat valt je op als je de simulatie een aantal keer runt?
```

```{solution} ex-brownian-3
### YOUR CODE HERE ###
```


We zouden gevoel willen krijgen voor het aantal botsingen dat per tijdseenheid plaatsvindt. 
Elke keer dat er een botsing plaatsvindt, zou de counter met 1 omhoog moeten gaan.
Idealiter wordt het aantal botsingen opgeslagen in een array zodat je het aantal botsingen als functie van de tijd kunt weergeven.

```{exercise}
Pas bovenstaand idee toe in de eerder gemaakte code.
Plot hieronder het aantal botsingen als functie van de tijd.
```

```python
plt.figure()
plt.plot(collision_history)
plt.xlabel("Tijdstap")
plt.ylabel("Aantal botsingen")
plt.title("Botsingen per tijdstap")
plt.grid()
plt.show()

print("Totaal aantal botsingen:", sum(collision_history))

totaal_botsingen = np.cumsum(collision_history)

plt.figure()
plt.plot(totaal_botsingen)
plt.xlabel("Tijdstap")
plt.ylabel("Totaal aantal botsingen")
plt.title("Cumulatief aantal botsingen")
plt.grid()
plt.show()
```

```{warning} 🌶 Let op!
:icon: false
De onderstaande opdrachten vallen buiten de stof maar tellen mee als je excellent wilt behalen.
```

In zulke fysica modellen is de afgelegde weg (afstand tussen begin en eindpunt) van belang.
Deze afgelegde weg zegt iets over de snelheid van difussie.
Idealiter bekijken we een histogram.
Maar voor een histogram hebben we veel deeltjes nodig.



```{exercise} Afgelegde weg 🌶
:label: ex-brownian-4

- Maak een simulatie met 361 deeltjes, waarvan 1 zwaar deeltje.
- Houd rekening met de boxgrootte, deze moet mee schalen!
- Maak een histogram van de afgelegde weg voor alle deeltjes. 
- Geef de afgelegde weg van het grote deeltje duidelijk aan.
```


```python tags=["NB2_brownian_distance_histogram"] editable=true slideshow={"slide_type": ""}
### YOUR CODE HERE ###
# Meer deeltjes -> grotere box
N = 361
Box_size_0 = 30
Box_length_0 = Box_size_0 / 2
Box_length = Box_length_0

particles = []

# 360 lichte deeltjes
for i in range(N - 1):
    vx = np.random.uniform(-v_0, v_0)
    vy = np.random.choice([-1, 1]) * np.sqrt(v_0**2 - vx**2)
    pos = Box_length_0 * np.random.uniform(-1, 1, 2)

    particles.append(ParticleClass( m=1.0, v=[vx, vy], r=pos, R=0.5, c='blue'))

# 1 zwaar deeltje
particles.append(ParticleClass(m=20.0, v=[0, 0], r=[0, 0], R=0.5, c='red'))

# Beginposities opslaan
start_positions = [p.r.copy() for p in particles]

# Simulatie uitvoeren
for step in range(1000):

    for p in particles:
        p.update_position()
        p.boxcollision()

    handle_collisions(particles)

# Afgelegde weg bepalen
afstanden = []

for i, p in enumerate(particles):

    dx = p.r[0] - start_positions[i][0]
    dy = p.r[1] - start_positions[i][1]

    afstand = np.sqrt(dx**2 + dy**2)
    afstanden.append(afstand)

# Afstand zwaar deeltje
zware_afstand = afstanden[-1]

# Histogram
plt.figure(figsize=(8,5))

plt.hist(afstanden, bins=20, color='skyblue', edgecolor='black')

plt.axvline(zware_afstand, color='red', linewidth=3, label=f'Zwaar deeltje ({zware_afstand:.2f})')

plt.xlabel("Afgelegde weg")
plt.ylabel("Aantal deeltjes")
plt.title("Histogram van de afgelegde weg")
plt.legend()
plt.grid()

plt.show()

print("Afgelegde weg zwaar deeltje =", zware_afstand)
```

En nu we toch bezig zijn met twee verschillende deeltjes.... 

We kunnen twee "groepen" van deeltjes aanmaken, elk  met een andere massa. Als we dan de zwaartekracht aan zetten, dan zouden we verwachten dat de lichtere deeltjes boven komen "drijven".

```{exercise} Onderzoek dit vermoeden 🌶
- maak daartoe de box 2x zo hoog als breed
- verdubbel het totaal aantal deeltjes
- zet een artificieel grote zwaartekracht aan
```

```python

Box_width = 10
Box_height = 20   # 2x zo hoog als breed

N = 80            # dubbel aantal deeltjes
v_0 = 1
g = 0.05          # artificieel grote zwaartekracht

particles = []

# Lichte deeltjes (blauw)
for i in range(N//2):

    vx = np.random.uniform(-v_0, v_0)
    vy = np.random.choice([-1, 1]) * np.sqrt(v_0**2 - vx**2)

    pos = [np.random.uniform(-Box_width/2 + 0.5, Box_width/2 - 0.5), np.random.uniform(-Box_height/2 + 0.5, Box_height/2 - 0.5)]

    particles.append(ParticleClass(m=1,v=[vx, vy], r=pos, R=0.5, c='blue'))

# Zware deeltjes (rood)
for i in range(N//2):

    vx = np.random.uniform(-v_0, v_0)
    vy = np.random.choice([-1, 1]) * np.sqrt(v_0**2 - vx**2)

    pos = [np.random.uniform(-Box_width/2 + 0.5, Box_width/2 - 0.5), np.random.uniform(-Box_height/2 + 0.5, Box_height/2 - 0.5)]

    particles.append(ParticleClass( m=5, v=[vx, vy], r=pos, R=0.5, c='red'))

# Simulatie
for step in range(5000):

    for p in particles:

        # zwaartekracht
        p.v[1] -= g * dt

        p.update_position()

        # horizontale wand
        if abs(p.r[0]) + p.R > Box_width/2:
            p.v[0] *= -1

        # verticale wand
        if abs(p.r[1]) + p.R > Box_height/2:
            p.v[1] *= -1

    handle_collisions(particles)

# Plot eindtoestand
plt.figure(figsize=(6,10))

for p in particles:
    plt.plot(p.r[0], p.r[1], '.', color=p.c, markersize=10)

plt.xlim(-Box_width/2, Box_width/2)
plt.ylim(-Box_height/2, Box_height/2)

plt.xlabel("x")
plt.ylabel("y")
plt.title("Blauw: lichte deeltjes | Rood: zware deeltjes")

plt.grid()
plt.show()
```

```python

```
