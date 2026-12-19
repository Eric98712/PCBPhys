"""Static scientific figure, read only from the published/run tables."""
import csv
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import MultipleLocator

OUT=Path(__file__).resolve().parent/'results'
INK,BLUE,AMBER,MUTED,LINE='#162e3c','#006b76','#bf520f','#435d6d','#dbe5eb'


def plot():
    fonts={f.name for f in fm.fontManager.ttflist}
    fam=next((f for f in ['Microsoft YaHei','Noto Sans CJK SC','Source Han Sans SC','PingFang SC','SimHei'] if f in fonts),None)
    if not fam:
        print("No CJK font. Skipping chart regeneration. See CSV/JSON results.")
        return
    plt.rcParams.update({'font.family':fam, 'font.size':11,'text.color':INK,
                         'axes.labelcolor':MUTED,'axes.edgecolor':LINE,
                         'xtick.color':MUTED,'ytick.color':MUTED,'axes.unicode_minus':False})
    fig=plt.figure(figsize=(10.6,8.3),facecolor='white')
    def label(x,y,txt,sz=11,**kw):
        fig.text(x,y,txt,fontsize=sz,ha='left',va='top',**kw)
    def base(ax):
        for s in ['top','right','left']:ax.spines[s].set_visible(False)
        ax.tick_params(length=0,pad=7,labelsize=10)
        ax.grid(axis='y',color=LINE,lw=.75)
        ax.set_axisbelow(True)
    def read(name):
        with (OUT/name).open(encoding='utf8') as f:
            return list(csv.DictReader(f))
    label(.067,.974,'PCBPhys   /   实测对照     01',10,color=BLUE,weight='bold')
    label(.067,.931,'同一模型的可信范围，随工况和频段变化',20,weight='bold')
    ax=fig.add_axes([.115,.574,.84,.213])
    base(ax)
    label(.067,.862,'过孔温度  /  °C',13,weight='bold')
    rows=read('thermal.csv')
    fine=[r for r in rows if r['scenario']=='fine']
    cold=[r for r in rows if r['scenario']=='cold_rho']
    mid=[r for r in rows if r['scenario']=='medium']
    t=lambda rs,k:np.array([float(r[k]) for r in rs])
    x=np.arange(4)
    for j,(r,col,title,marker,field) in enumerate(
        [(fine,INK,'实测','o','measured_via_C'),(mid,BLUE,'计入铜阻温漂','s','via_C'),(cold,AMBER,'铜阻固定在 25°C','^','via_C')]):
        ax.scatter(x+(j-1)*.21,t(r,field),s=52,color=col,marker=marker,label=title,zorder=4)
        for k,v in enumerate(t(r,field)):
            ax.text(k+(j-1)*.21,v+5.2,f'{v:.1f}',fontsize=10,ha='center',color=col)
    ax.set_xticks(x,[f"{r['width_mil']} mil   ·   {float(r['current_A']):g} A" for r in fine])
    ax.set_xlim(-.54,3.54)
    ax.set_ylim(18,130)
    ax.set_yticks([25,50,75,100,125])
    ax.legend(frameon=False,ncol=3,loc='lower right',bbox_to_anchor=(1.01,1.02),handletextpad=.3,fontsize=10)
    label(.067,.516,'两组计算都用 1 mm 最大网格步长，环境 25°C。固定铜阻的模型在高温工况下明显低估温度。',10,color=MUTED)
    label(.067,.443,'阶跃微带线反射幅度  /  $|S_{11}|$',13,weight='bold')
    ax=fig.add_axes([.115,.143,.84,.231])
    base(ax)
    rf=read('rf_sweep.csv')
    freq=t(rf,'f_GHz')
    ax.axvspan(6,14,color='#f4f7fa',zorder=0)
    ax.axvline(6,ls=':',lw=1.2,c=MUTED)
    ax.plot(freq,t(rf,'TUG_abs_S11'),color=INK,lw=2.1,label='实测经多线 TRL 校准')
    ax.plot(freq,t(rf,'model_abs_S11'),color=AMBER,lw=1.9,ls='--',label='无损准静态模型')
    ax.set_xlim(.1,14);ax.set_ylim(0,.7)
    ax.set_yticks([0,.2,.4,.6])
    ax.xaxis.set_major_locator(MultipleLocator(2))
    ax.legend(frameon=False,ncol=2,loc='lower right',bbox_to_anchor=(1.01,1.01),fontsize=10)
    ax.set_xlabel('频率  /  GHz',labelpad=4)
    summary=json.loads((OUT/'rf_summary.json').read_text(encoding='utf8'))['model']
    for x0,title,key in [(.3,'0.1–6 GHz','0p1_6'),(6.25,'6–14 GHz','6_14')]:
        ax.text(x0,.626,f"{title}    平均绝对误差 {summary['S11_mag_mae_'+key]:.3f}",color=BLUE,fontsize=10,weight='bold')
    label(.067,.055,'数据来自 Adam 与 Brooks 的过孔试验、Ziad Hatab 的 SMA 微带测试板。两组结果限于各自试件。',9,color=MUTED)
    fig.savefig(OUT/'comparison.png',dpi=170)
    plt.close(fig)


if __name__=='__main__':
    plot()
