import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
fig,ax=plt.subplots(figsize=(7.55,2.12))
colors=['#f7daa0','#164559','#118572']
for i,(l,h,lab) in enumerate([(3.74031,3.800,'Previous result'),(3.74052,3.76789,'New result'),(3.74154,3.76666,'Slopes .965 and .962'),(3.74052,3.765,'Expansion slope .961')]):
    ax.barh(3-i,.066,left=3.737,height=.63,color='#dbefeb')
    ax.barh(3-i,h-l,left=l,height=.63,color=colors[0] if not i else colors[1],zorder=2)
    ax.text((l+h)/2,3-i,format(l,'.5f')+'  to  '+format(h,'.5f'),fontsize=9.2,fontweight='bold',ha='center',va='center',color=colors[1] if not i else 'white',zorder=3)
    ax.text(3.736,3-i,lab,ha='right',va='center',fontsize=9.5,color=colors[1])
ax.set_xlim(3.716,3.803)
ax.set_ylim(-.56,3.55)
ax.set_yticks([])
ax.set_xticks([3.74,3.75,3.76,3.77,3.78,3.79,3.8])
ax.tick_params(axis='x',colors=colors[1],labelsize=9,length=0)
ax.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
for sp in ax.spines.values():sp.set_visible(False)
ax.set_xlabel('Expansion fixed point in log capital',color=colors[1],fontsize=9.4)
fig.tight_layout(pad=.15)
fig.savefig('wh_chart.pdf')
