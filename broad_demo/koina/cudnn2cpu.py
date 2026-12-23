"""Rewrite a Prosit SavedModel that uses the GPU-only CudnnRNN op into plain CPU ops.
Weights are unchanged: each CudnnRNN(GRU) node is replaced by the same recurrence. usage: SRC DST"""
import sys, os
os.environ['TF_CPP_MIN_LOG_LEVEL']='3'; os.environ['CUDA_VISIBLE_DEVICES']='-1'
import tensorflow as tf
v1=tf.compat.v1; v1.disable_eager_execution()
def gru(x,h0,params,u):                      # x [T,B,I]; CuDNN order r,z,h: all W, all R, all bW, all bR
    T=x.shape[0]; I=x.shape[2]; assert T and I, x.shape
    p=tf.split(params,[u*I]*3+[u*u]*3+[u]*6)
    W=[tf.reshape(t,[u,I]) for t in p[:3]]; R=[tf.reshape(t,[u,u]) for t in p[3:6]]; bw=p[6:9]; br=p[9:]
    wx=[tf.tensordot(x,tf.transpose(W[k]),1)+bw[k] for k in range(3)]
    h=h0[0]; out=[]
    for t in range(T):
        rh=[tf.matmul(h,R[k],transpose_b=True)+br[k] for k in range(3)]
        r=tf.sigmoid(wx[0][t]+rh[0]); z=tf.sigmoid(wx[1][t]+rh[1])
        h=(1-z)*tf.tanh(wx[2][t]+r*rh[2])+z*h; out.append(h)
    return tf.stack(out), h[None]
src,dst=sys.argv[1:3]
from tensorflow.core.protobuf import saved_model_pb2
pb=saved_model_pb2.SavedModel(); pb.ParseFromString(open(src+'/saved_model.pb','rb').read())
mg=pb.meta_graphs[0]; sig=mg.signature_def['serving_default']; gd=mg.graph_def
ck=tf.train.load_checkpoint(src+'/variables/variables')
gd=v1.graph_util.extract_sub_graph(gd,[t.name.split(':')[0] for t in sig.outputs.values()])
for n in gd.node:                            # freeze variables straight from the checkpoint
    for a in ('_class','_output_shapes'):
        if a in n.attr: del n.attr[a]
    if n.op=='VariableV2':
        val=ck.get_tensor(n.name); n.op='Const'; dt=n.attr['dtype'].type; n.ClearField('attr')
        n.attr['dtype'].type=dt; n.attr['value'].tensor.CopyFrom(tf.make_tensor_proto(val))
nodes={n.name:n for n in gd.node}
units={}
g0=tf.Graph()
with g0.as_default(): v1.import_graph_def(gd,name='')
order=[o for o in g0.get_operations() if o.type=='CudnnRNN']       # creation order == topological
for o in order:
    assert o.get_attr('rnn_mode')==b'gru' and o.get_attr('direction')==b'unidirectional' and o.get_attr('input_mode')==b'linear_input', o.node_def
    units[o.name]=o
print(os.path.basename(os.path.dirname(os.path.dirname(src))),len(order),'CudnnRNN;',[ (str(o.inputs[0].shape),str(o.inputs[1].shape),str(o.inputs[3].shape), o.get_attr('dropout')) for o in order])
by={n.name:n for n in gd.node}               # GPU Gather yields 0 for out-of-range tokens, CPU raises: append zero rows
import numpy as np
for n in gd.node:
    if n.op in('GatherV2','Gather') and 'embedding' in n.name:
        c=by[n.input[0].split(':')[0]]
        while c.op=='Identity': c=by[c.input[0]]
        a=tf.make_ndarray(c.attr['value'].tensor); print('embedding',a.shape)
        c.attr['value'].tensor.CopyFrom(tf.make_tensor_proto(np.vstack([a,np.zeros((64-len(a),a.shape[1]),a.dtype)])))
stub=tf.compat.v1.GraphDef(); stub.CopyFrom(gd)
for n in stub.node:                          # dead placeholders: every consumer is remapped to the CPU GRU below
    if n.op=='CudnnRNN': n.op='IdentityN'; n.ClearField('attr'); n.attr['T'].list.type.extend([1]*4)
g=tf.Graph()
with g.as_default():
    remap={}
    inputs={k:v1.placeholder(tf.as_dtype(t.dtype),[None if d.size<0 else d.size for d in t.tensor_shape.dim],name=t.name.split(':')[0]) for k,t in sig.inputs.items()}
    remap={t.name:inputs[k] for k,t in sig.inputs.items()}
    def pull(names,i):
        sub=v1.graph_util.extract_sub_graph(stub,[n.split(':')[0] for n in names])
        used={x if ':' in x else x+':0' for n in sub.node for x in n.input}
        im={k:v for k,v in remap.items() if k in used}
        return v1.import_graph_def(sub,input_map=im,return_elements=names,name=f'p{i}')
    for i,o in enumerate(order):
        x,h0,pr=pull([o.inputs[0].name,o.inputs[1].name,o.inputs[3].name],i)
        x.set_shape(o.inputs[0].shape)
        u=int(o.inputs[1].shape[-1] or o.outputs[0].shape[-1])
        y,h=gru(x,h0,pr,u); y.set_shape(o.outputs[0].shape)
        remap[o.name+':0']=y; remap[o.name+':1']=h
    fin=pull([t.name for t in sig.outputs.values()],'out')
    outputs={k:tf.identity(f,name=t.name.split(':')[0].replace('/','_')+'_cpu') for (k,t),f in zip(sig.outputs.items(),fin)}
    for k,t in sig.outputs.items(): outputs[k].set_shape([None if d.size<0 else d.size for d in t.tensor_shape.dim])
    assert not [o for o in g.get_operations() if o.type=='CudnnRNN']
    gx=v1.graph_util.extract_sub_graph(g.as_graph_def(),[o.op.name for o in outputs.values()])
g2=tf.Graph()
with g2.as_default():
    v1.import_graph_def(gx,name='')
    inputs={k:g2.get_tensor_by_name(t.name) for k,t in inputs.items()}; outputs={k:g2.get_tensor_by_name(t.name) for k,t in outputs.items()}
    with v1.Session(graph=g2) as s: v1.saved_model.simple_save(s,dst,inputs,outputs)
print('saved',dst)
