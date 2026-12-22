"""Render only when both plot datasets have completed and passed preparation."""
import json,time,traceback
from prepare_annotation import BASE,save_json

def main():
 path=BASE/'annotation_figure_status.json'
 state={'status':'running','stage':'waiting_for_expression_data','started':time.strftime('%F %T')}
 try:
  while True:
   states=[]
   for lin in ['fibro','endo']:
    p=BASE/(lin+'_preparation_status.json');states.append(json.loads(p.read_text()) if p.exists() else {'status':'pending'})
   if any(s['status']=='failed' for s in states):raise RuntimeError('A preparation failed; figure was not marked complete.')
   state.update(preparation=states,updated=time.strftime('%F %T'));save_json(path,state)
   if all(s['status']=='complete' and s.get('source_unchanged') for s in states):break
   time.sleep(30)
  state['stage']='render';save_json(path,state)
  from plot_annotation import main as render
  render()
  state.update(status='complete',stage='complete',finished=time.strftime('%F %T'));save_json(path,state)
 except BaseException:
  state.update(status='failed',error=traceback.format_exc());save_json(path,state);raise

if __name__=='__main__':main()
