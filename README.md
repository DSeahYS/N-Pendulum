# N-Plus Pendulum Simulation

A high-fidelity, interactive simulation of an N-link pendulum system (where N = 2 to 5) running in the browser. This project demonstrates chaotic motion governed by generalized Lagrangian dynamics.

![N-Pendulum Demo](https://via.placeholder.com/800x400?text=Simulation+Preview)

## Features

-   **Variable N-Pendulums**: Seamlessly switch between 2, 3, 4, or 5 linked pendulums.
-   **Chaotic Dynamics**: Mathematical modeling using the Euler-Lagrange equations to produce true chaotic behavior.
-   **Real-Time Physics Dashboard**: Live graphs displaying:
    -   Total Energy ($H = T + V$)
    -   Kinetic Energy ($T$)
    -   Potential Energy ($V$)
    -   Angular Velocity of the last bob ($\omega_n$)
    -   Angular Acceleration of the last bob ($\alpha_n$)
-   **Educational Mode**: A "Live Subtitles" system that cycles through explanations of the physics and math as you watch.
-   **Interactive Controls**:
    -   **N-Slider**: Change the number of links.
    -   **Initial Angle**: Set the starting configuration (e.g., rigid vertical drop).
    -   **Navigation**: Manual controls for the subtitle explanations.
    -   **Read All**: Full script access for deep divers.
-   **Neon Aesthetics**: Modern dark-mode UI with glassmorphism controls and glowing trails.

## How It Works

The simulation solves the **Euler-Lagrange equations** of motion for an N-link rigid body system:

$$ \frac{d}{dt}\left(\frac{\partial L}{\partial \dot{q}}\right) - \frac{\partial L}{\partial q} = 0 $$

Where $L = T - V$.

The system constructs the Mass Matrix ($M$) and Force Vector ($F$) dynamically for any $N$, solves the linear system $M\ddot{\theta} = F$ using Gaussian elimination, and integrates state over time using a **Runge-Kutta 4 (RK4)** solver for stability.

## Usage

1.  Clone the repository:
    ```bash
    git clone https://github.com/DSeahYS/N-Pendulum.git
    ```
2.  Open `index.html` in any modern web browser.
3.  No build step or server required!

## License

MIT License. Free to use for educational purposes.
