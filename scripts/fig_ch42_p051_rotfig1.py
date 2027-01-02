# Crop Fig. 1 of Roshko (1993) (page 3, printed rotated), rotate upright, save as figures/ch42_p051_fig1.pdf
import pymupdf as fitz, io, json, datetime, os, sys
from PIL import Image
pdf='C:/Users/tvivek/it_tsf/notes/papers/pdf/ch42_p051.pdf'; rect=[38,88,392,600]; out='C:/Users/tvivek/it_tsf/figures/ch42_p051_fig1.pdf'
if os.path.exists(out): sys.exit('exists')
d=fitz.open(pdf); pix=d[2].get_pixmap(dpi=150,clip=fitz.Rect(*rect))
im=Image.open(io.BytesIO(pix.tobytes('png'))).rotate(-90,expand=True); b=io.BytesIO(); im.save(b,'PNG')
n=fitz.open(); pg=n.new_page(width=im.width*72/150,height=im.height*72/150); pg.insert_image(pg.rect,stream=b.getvalue())
n.set_metadata({'title':'ch42_p051_fig1','subject':json.dumps({'script':os.path.abspath(__file__),'source_pdf':pdf,'page':3,'rect_pt':rect,'kind':'raster crop, rotated 90 deg cw','created':datetime.datetime.now().isoformat()}),'creator':'PyMuPDF'})
n.save(out,garbage=4,deflate=True)
