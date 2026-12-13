"""Verify the complete single-skin aperture transfer before any light transport.

The first register describes the original building lots. The second replaces
the four donor files and moves selected faces into one shared light layer.
The winding-sensitive comparison is bitwise, and allows a different order.
"""
import json
from pathlib import Path
import numpy as np
from receipt import digest
from hashlib import sha256

def faces(p):
    with np.load(p) as z:
        k=z['kinds']==6
        return np.ascontiguousarray(z['vertices'][z['faces'][k]],dtype='<f4')
def packed(a):
    rows=np.concatenate(a)
    assert rows.shape[1:]==(3,3)
    return np.sort(rows.reshape(-1,9).view('V36').reshape(-1))
def verify(base,stage):
    r=json.loads((stage/'stage.json').read_text())
    src=[];out=[];n=0
    for key,record in r.items():
        if key=='lights':continue
        p=base/(key+'.npz');q=stage/'stage'/p.name
        if not p.is_file():p=base.parent/p.name
        assert digest(p)==record['source'] and digest(q)==record['stage'],key
        a,b=faces(p),faces(q)
        src.append(a);out.append(b)
        assert len(a)-len(b)==record['removed'];n+=len(a)-len(b)
    lamp=stage/'stage/scene_lights.npz'
    assert digest(lamp)==r['lights']['stage']
    out.append(faces(lamp));assert len(out[-1])==n==r['lights']['faces']
    with np.load(lamp) as z:
        v=z['vertices'];f=z['faces'];uv=z['uv'];norm=z['normals']
        assert np.all(z['kinds']==6) and np.all(uv< -60)
        assert np.isfinite(uv).all() and np.isfinite(norm).all()
        assert len(v)==len(uv)==len(norm)
        e=v[f[:,1]]-v[f[:,0]];g=v[f[:,2]]-v[f[:,0]]
        face=np.cross(e,g);addr=np.linalg.norm(face,axis=1,keepdims=True)
        assert addr.min()>0
        c=np.einsum('ij,ikj->ik',face/addr,norm[f])
        assert (c>0).all(),c.min()
    first,second=packed(src),packed(out)
    assert np.array_equal(first,second)
    return {'unchanged_oriented_faces':len(first),'transferred':int(n),'min_normal_alignment':round(float(np.min(c)),9),
        'sha256_packed_le_f32':sha256(first).hexdigest(),'uv_bound':float(uv.max())}
def verify_loaded(path,files):
    def sha(name):return files['modules/architecture/'+name]['sha256']
    survey=json.loads((path/'street.json').read_text())['glass']
    assert len(survey)==3 and all(lot['min_nz']>.92 for lot in survey.values())
    if not (path/'stage.json').exists():
        return dict(camera_and_shadow=all(sha(name)==v['sha256'] for name,v in survey.items()))
    split=json.loads((path/'stage.json').read_text())
    assert set(split)=={Path(p).stem for p in survey}|{'scene_cassilly','lights'}
    for name,v in survey.items():assert split[Path(name).stem]['source']==v['sha256']
    before={}
    bridge={}
    row={}
    if (path/'transfer37.json').is_file():
        assert sha('transfer37.json')=='cb88fe269579fb848c77c238004a227a429ade0e18438b0e49003764acb0adbb'
        assert sha('row06.json')=='3cec0caf32cd8ba89871080b38b991033bcf38a8d1adda24611dc4c05e3c377b'
        row=json.loads((path/'row06.json').read_text())
        for name,signature in {**row['replace'],**row['add']}.items():
            assert sha(name)==signature,name
        bridge=json.loads((path/'transfer37.json').read_text())
        assert sha('transfer37.npz')==bridge['map']
        assert bridge['lights_before']==split['lights']['stage']
        assert bridge['lights_after']==sha('scene_lights.npz')
        assert bridge['dressing']==sha('scene_dressing.npz')
        assert bridge['ground']['file']==sha('scene_transoms.npz')
        assert bridge['ground']['solid_faces']==0 and bridge['ground']['faces']==22680
        assert files['director/lumen/glass.inl']['sha256'].startswith('92a35298a689')
        for f,h in bridge['after'].items():
            assert sha(f)==h and bridge['before'][f]==split[Path(f).stem]['stage']
        with np.load(path/'transfer37.npz') as book,np.load(path/'scene_lights.npz') as lights:
            c=book['correspondence']
            assert sha256(c).hexdigest()==bridge['ordered_index'] and c.shape==(275450,9)
            assert np.array_equal(np.sort(c[:,5]),np.arange(len(c)))
            assert np.array_equal(lights['faces'][c[:,5]],c[:,6:9])
            xyz=lights['vertices']
            for i,name in enumerate(bridge['owner']):
                local=c[c[:,0]==i]
                check=bridge['groups'][name]
                assert len(np.unique(local[:,1]))==len(local)==check['faces']==split[name]['removed']
                assert sha256(xyz[local[:,6:9]]).hexdigest()==check['new_ordered_xyz']
        with np.load(path/'scene_transoms.npz') as sheet:
            assert len(sheet['faces'])==22680 and np.all(sheet['kinds']==6)
    # The revised towers change glass well beyond the curved panes. Verify
    # the complete six-file relocation and the original donor chain together.
    if (path/'skyline.json').is_file():
        assert sha('skyline.json')=='15cfef7be88969c1af6b4dd5f9f6f3ebf63b856934c145c2f7246a6c3371be36'
        r=json.loads((path/'skyline.json').read_text())
        before=r['before']
        assert len(before)==6 and before.keys()==r['replace'].keys()
        for f,h in {**r['replace'],**r['unchanged']}.items():
            if bridge and f in ('scene_lights.npz','scene_dressing.npz'):continue
            if row and f in row['before_bridge']:
                assert h==row['before_bridge'][f] and sha(f)==row['replace'][f],f
            elif f=='dynamic.py':
                # Tide changes the Newport cloth only. The clock, glass and
                # focusing drive are identical to the certified tower revision.
                assert h=='454ce86d1cf066ece22fb90601862c66cff160f449909071bd69cd4e0dd2c9f4'
                assert sha(f)=='f42bf15ef6918f229b1287f41a8f039e0039de959e6bff7d74d671964fbab432'
            else:assert sha(f)==h,f
    if bridge:
        before.update(bridge['before'])
        before['scene_lights.npz']=bridge['lights_before']
    for name,v in split.items():
        file=('scene_lights' if name=='lights' else name)+'.npz'
        assert before.get(file,sha(file))==v['stage'],file
    assert sum(v.get('removed',0) for v in split.values())==split['lights']['faces']
    return dict(camera_and_shadow=True,transferred=split['lights']['faces'],mesh=sha('scene_lights.npz'),
                moved_towers=bool(before),transoms=bridge['ground'] if bridge else None)
if __name__=='__main__':
    m=Path(__file__).resolve().parents[2]/'modules'
    print(json.dumps(verify(m/'architecture/r2',m/'arch_interiors_glass'),indent=2))
