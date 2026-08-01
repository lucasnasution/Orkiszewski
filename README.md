# Orkiszewski Multiphase Flow Pressure Traverse Calculator

Computes the vertical pressure profile in oil and gas well tubing using the **Orkiszewski (1967)** correlation.  
This implementation handles **bubble, slug, transition, and mist flow regimes** with regime‑dependent holdup, density, and friction gradient calculations.  
It replaces manual chart lookups with digitized data and modern PVT correlations.

---

## 📖 Background

The Orkiszewski method is one of the most widely used correlations for predicting multiphase flow pressure gradients in vertical wells.  
It was originally published in:

> Brown, Kermit E. *The Technology of Artificial Lift Methods*, Volume I.  
> PennWell Publishing Company, Appendix C.6 (Procedure and worked examples).

This repository provides a **numerical implementation** of the method, including:

- Flow regime determination (bubble, slug, transition, mist).
- Average density and friction gradient calculations.
- Iterative slip‑velocity evaluation using digitized **Griffith & Wallis (1961)** and **Duns & Ros (1963)** charts.
- Pressure traverse computation from wellhead or bottomhole conditions.

---

## ⚙️ Features

- **Gas Z‑factor**: Dranchuk–Abou‑Kassem (1975) EOS.
- **Gas viscosity**: Lee, Gonzalez & Eakin (1966).
- **Solution GOR (Rs) & Oil FVF (Bo)**: Standing (1947/1981).
- **Oil viscosity**: Beggs & Robinson (1975).
- **Water density & viscosity**: McCain (1991).
- **Holdup correlations**: Digitized Orkiszewski figures (Figs. 2.74, 2.75).

---

## 🚀 Usage

Clone the repository and run the script:

```bash
git clone https://github.com/yourusername/orkiszewski.git
cd orkiszweski
python orkiszewski.py

## Example output:
   0.0 ft     500.00 psia
 100.0 ft     520.34 psia
 200.0 ft     540.81 psia
 ...

## 🧪 Example Parameters

Inside orkiszewski.py you can adjust:

p_start = 500.0       # starting pressure (psia)
depth_inc = 100.0     # depth increment (ft)
max_depth = 10000.0   # maximum depth (ft)
q_o = 1000.0          # oil rate (STB/d)
q_w = 100.0           # water rate (STB/d)
q_g = 1.0             # gas rate (MMscf/d)
d_tubing = 2.441/12.0 # tubing diameter (ft)
gamma_o = 0.85        # oil specific gravity
gamma_g = 0.65        # gas specific gravity
gamma_w = 1.07        # water specific gravity
T_surf = 80.0         # surface temperature (°F)
T_grad = 0.01         # temperature gradient (°F/ft)
rho_o_stock = 53.0    # stock-tank oil density (lb/ft³)
rho_w_stock = 62.4    # water density (lb/ft³)
Rsb = 500.0           # bubble-point solution GOR (scf/STB)

##📜 License
MIT License — free to use, modify, and distribute with attribution.

##✍️ Author
Developed by Lucas Nasution  
Petroleum Engineer | Researcher | Open‑source contributor