import pypdf,re,glob
fn=glob.glob('Design and analysis*.pdf')[0]
r=pypdf.PdfReader(fn)
print(len(r.pages))
out=[]
for i,p in enumerate(r.pages):
    t=p.extract_text() or ''
    out.append(f'=====PAGE {i+1}\n'+t)
    if re.search(r'7\.1\s+Consider the experiment described|7\.27\s+Suppose that you are',t): print('ch7 ex',i+1)
open('_out/book_text.txt','w',encoding='utf8').write('\n'.join(out))
