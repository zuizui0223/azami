"""Synthetic regression cases only. No real audit labels."""
from detector14 import *
def test_negatives():
    dims=pd.DataFrame({'width':[100]*5,'height':[100]*5},index=list('abcde'))
    data=[]
    for i,state in zip('abcde',['assessable','no_target','no_target','unassessable','assessable']):
        fields=['1','visible_capitulum',1,1,25,25] if state=='assessable' else ['']*6
        data.append([i,'adjudicated',state,*fields])
    g=pd.DataFrame(data,columns='audit_id annotation_status assessability gt_index gt_label gt_x1 gt_y1 gt_x2 gt_y2'.split())
    b=pd.DataFrame([[i,c,1,1,25,25] for i,c in zip('abcd',[.8,.25,.24,.9])],columns='queue_id yolo_conf bbox_x1 bbox_y1 bbox_x2 bbox_y2'.split())
    for bad in [g.iloc[:4],g.assign(annotation_status='complete'),g.assign(gt_x2=0),pd.concat([g,g.iloc[[1]]])]:
        try:prepare(bad,dims)
        except ValueError:continue
        raise AssertionError('accepted invalid input')
    with tempfile.TemporaryDirectory() as tmp:
        engine=Path('../../legacy/ch1_global/v2/17_evaluate_detector_audit.py')
        if __name__=='__main__' and len(sys.argv)>1:engine=Path(sys.argv[1])
        score(g,dims,b,engine,tmp)
        r=json.loads((Path(tmp)/'detector_audit_metrics.json').read_text())
        assert r['n_assessable_images']==4
        for suffix in ['true_positive','false_positive','true_negative','false_negative']:
            assert r['image_presence_'+suffix]==1
            if suffix!='true_negative': assert r['box_'+suffix]==1
if __name__=='__main__':test_negatives()
