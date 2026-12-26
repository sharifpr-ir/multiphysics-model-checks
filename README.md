# Multiphysics Model Checks

Thirteen small models with exact answers: heat transfer, laminar flow, electrostatics, Joule heating, thermal stress and reaction with diffusion. Build one in COMSOL Multiphysics, Ansys, OpenFOAM, FEniCS or your own code before you trust the large model. Every value is reproduced by a short Python solver in this repository.

[راهنمای فارسی](#راهنمای-فارسی)

## The checks

| # | Model and data | Result | Exact value |
|---|---|---|---|
| 1 | Wall 0.1 m thick, k = 20 W/(m K), heat source 1 MW/m³, both faces at 20 °C | highest temperature | 82.50 °C |
| 2 | Wall 0.2 m thick, k = 0.8; inside 25 °C, h = 10 W/(m² K); outside −5 °C, h = 25 | heat flux, inner face | 76.92 W/m², 17.31 °C |
| 3 | Insulation from r = 50 to 100 mm, k = 0.05, faces at 200 and 50 °C | heat loss, temperature at r = 75 mm | 67.99 W/m, 112.26 °C |
| 4 | Pin fin, diameter 5 mm, length 50 mm, k = 200, h = 50, base 100 °C, air 20 °C, insulated tip | tip temperature, heat into the fin | 83.46 °C, 2.705 W |
| 5 | Steel slab 20 mm thick at 100 °C, both faces suddenly at 0 °C; k = 45, ρ = 7850 kg/m³, cp = 475 J/(kg K) | centre after 5 s | 28.73 °C |
| 6 | Square plate, side y = 1 at 100 °C, other sides at 0 °C | centre, point (0.5, 0.75) | 25.00 °C, 54.05 °C |
| 7 | Water (μ = 0.001 Pa s) between plates 2 mm apart, mean velocity 0.05 m/s | pressure drop, highest velocity | 150 Pa/m, 0.075 m/s |
| 8 | The same water in a pipe of 10 mm diameter, mean velocity 0.1 m/s | pressure drop, highest velocity | 32 Pa/m, 0.2 m/s |
| 9 | Laminar pipe flow with constant wall temperature, far from the inlet | Nusselt number | 3.657 |
| 10 | Coaxial cable, radii 0.5 and 1.75 mm, relative permittivity 2.25, 100 V | capacitance, highest field | 99.92 pF/m, 159.7 kV/m |
| 11 | Wire of 2 mm diameter, 20 A, resistivity 1.1e-6 Ω m, k = 11.3, h = 100, air 20 °C | surface temperature, centre minus surface | 242.9 °C, 0.986 K |
| 12 | Bimetal strip 50 mm long, two layers of 0.5 mm, heated by 50 K, one end fixed; E = 105 and 141 GPa, α = 19e-6 and 1.3e-6 1/K | tip deflection | 1.650 mm |
| 13 | Layer 1 mm thick, one face at c0, other face closed; D = 1e-9 m²/s, first-order rate 0.004 1/s | c/c0 at the closed face, effectiveness | 0.2658, 0.4820 |

The formulas are in [`checks.py`](checks.py) and the 22 values in [`checks.csv`](checks.csv).

## If your model disagrees

- **Checks 3, 8, 10 and 11 are wrong by a factor of 2π or by a length.** An axisymmetric or 2D model gives a value for one radian or one metre, or for the whole ring, depending on the integration settings. Find out which one you are reading.
- **You modelled half of a symmetric part.** Temperatures are right, heat flows are half.
- **Checks 7 and 8 give too much pressure drop.** The inlet region is included. In check 8 the flow needs about 0.05 Re D = 0.5 m to develop.
- **Check 9 is above 3.657.** The thermal inlet region is long: 0.05 Re Pr D is about 3.5 m for this water. Use the mean temperature weighted with the velocity, not the plain average.
- **Check 6 is good at the centre, but the heat flow through the hot side grows with every finer mesh.** The temperature jumps at the two corners, so that flux has no finite value. Do not use it to judge the mesh.
- **Check 5 is off at short times.** The first time step is too long, or the mesh is too coarse near the faces.
- **Check 12 is about 30 % high.** The model uses plane strain. The formula is for a narrow strip: use plane stress. With plane strain the deflection is about (1 + ν) times larger.

## How many elements?

Error in percent with linear elements of equal size:

| Quantity | 4 | 8 | 16 | 32 |
|---|---|---|---|---|
| Heat loss, check 3 | 0.279 | 0.070 | 0.018 | 0.004 |
| Pressure drop, check 7 | 6.667 | 1.587 | 0.392 | 0.098 |
| Capacitance, check 10 | 1.131 | 0.294 | 0.074 | 0.019 |
| Closed face, check 13 | 2.047 | 0.504 | 0.126 | 0.031 |

Half the element size gives a quarter of the error. If your own model does not follow such a rule, look for an error before you refine further. Software with quadratic elements needs fewer elements than this.

## Run it

```bash
pip install numpy
python checks.py
python -m unittest
```

`fem1d.py` is one short finite element solver. The same equation describes temperature, velocity, voltage and concentration, so it covers ten of the checks. Check 6 uses finite differences, check 9 an eigenvalue and check 12 the balance of force and moment.

The values were checked with this code, not with a commercial program. COMSOL Multiphysics is a trademark of COMSOL AB; this project is not connected with the company.

<div dir="rtl">

## راهنمای فارسی

پیش از ساختن مدل اصلی پروژه یا پایان‌نامه، یکی از این مدل‌های کوچک را با همان فیزیک در کامسول بسازید. جواب دقیق در جدول بالا هست و ساختن هر مدل زمان کمی می‌برد.

۱. مدلی را انتخاب کنید که به کار شما نزدیک است: مدل‌های ۱ تا ۶ برای انتقال حرارت، ۷ تا ۹ برای جریان، ۱۰ برای الکترواستاتیک، ۱۱ برای گرمایش ژول، ۱۲ برای تنش حرارتی و ۱۳ برای واکنش و نفوذ.

۲. هندسه را تا جای ممکن ساده بگیرید. برای لوله، سیم و کابل از حالت متقارن محوری استفاده کنید.

۳. داده‌ها را به صورت پارامتر وارد کنید و واحد هر کدام را بنویسید. بیشتر خطاها از واحد است.

۴. جواب را با سه شبکه بگیرید و خطا را در برابر اندازه شبکه رسم کنید.

۵. این مقایسه را در فصل اعتبارسنجی گزارش بیاورید: جواب دقیق، جواب نرم‌افزار و درصد اختلاف.

اگر عدد شما فرق دارد، بخش «If your model disagrees» علت‌های رایج را می‌گوید: انتگرال در حالت متقارن محوری، ناحیه ورودی لوله، گوشه‌هایی که دما در آنها جهش دارد و فرق تنش صفحه‌ای با کرنش صفحه‌ای.

این مجموعه را تیم شریف پروژه با کمک یک دستیار هوش مصنوعی ساخته است. توضیح بیشتر درباره کار با این نرم‌افزار در صفحه [پروژه کامسول](https://sharifpr.ir/comsol-projects/) هست. استفاده و تغییر آزاد است (مجوز MIT).

</div>
