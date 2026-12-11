from fractions import Fraction
import json
from pathlib import Path
from math import sqrt
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Polygon

base=Path(__file__).resolve().parent
raw=json.loads((base.parent/"rotation-witness.json").read_text())
points=[(float(Fraction(x))+float(Fraction(y))/2,sqrt(3)*float(Fraction(y))/2) for x,y in raw["points"]]
fig,ax=plt.subplots(figsize=(3.35,2.9))
ax.add_patch(Polygon([(0,0),(1,0),(.5,sqrt(3)/2)],closed=True,
                     facecolor="white",edgecolor="#18222a",linewidth=1.15))
for triple in [(0,5,12),(1,3,12),(2,4,12)]:
    ax.add_patch(Polygon([points[i] for i in triple],closed=True,facecolor="#b5d8e5",
                         edgecolor="#427188",linewidth=.85))
for k,mark in enumerate(["o","s","^","D"]):
    px,py=zip(*points[3*k:3*k+3])
    ax.scatter(px,py,color="#142d37",s=20,marker=mark,zorder=4,linewidths=.6,edgecolors="white")
ax.scatter(*points[12],color="#983d23",marker="o",s=23,zorder=5)
ax.set_aspect("equal");ax.axis("off");ax.set_xlim(-.028,1.028);ax.set_ylim(-.025,.9)
fig.savefig(base/"cyclic-layout.pdf",bbox_inches="tight",pad_inches=.012,
            metadata={"Title":"The cyclically optimal configuration and three active triangles"})
