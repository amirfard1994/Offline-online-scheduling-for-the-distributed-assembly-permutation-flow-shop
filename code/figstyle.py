import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['TeX Gyre Termes','Nimbus Roman','DejaVu Serif'],'mathtext.fontset':'stix','font.size':8,'axes.labelsize':8,'legend.fontsize':7,'xtick.labelsize':7,'ytick.labelsize':7,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'lines.linewidth':1.2,'pdf.fonttype':42,'legend.frameon':False})
from matplotlib import font_manager as fm; import glob
for f in glob.glob('/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyretermes-*.otf'): fm.fontManager.addfont(f)
COL=dict(RL='#0072B2',RLC='#56B4E9',RW='#E69F00',UN='#999999',IG='#009E73',SA='#CC79A7',VNS='#D55E00')
FIG='/mnt/user-data/outputs/SR-DAPFSP/figures/'
