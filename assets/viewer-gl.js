// Orthographic depth-buffered renderer. Cartesian displacement ellipsoids
// use analytic ray intersections. Bond cylinders meet at the midpoint.
"use strict";
function crystalRenderer(canvas) {
    const gl = canvas.getContext("webgl2", {alpha:true,antialias:true,preserveDrawingBuffer:true});
    if (!gl) return null;
    function program(vs, fs) {
        const p=gl.createProgram();
        function attach(kind,source){
            const s=gl.createShader(kind);
            gl.shaderSource(s,"#version 300 es\nprecision highp float;\n"+source);
            gl.compileShader(s);
            if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));
            gl.attachShader(p,s);
            gl.deleteShader(s);
        }
        attach(gl.VERTEX_SHADER,vs);
        attach(gl.FRAGMENT_SHADER,fs);
        gl.linkProgram(p);
        if(!gl.getProgramParameter(p,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(p));
        return {p,rot:gl.getUniformLocation(p,"rot"),scale:gl.getUniformLocation(p,"scale"),shift:gl.getUniformLocation(p,"shift")};
    }
    const lighting=[
        "vec3 illuminate(vec3 normal,vec3 base){",
        " vec3 key=normalize(vec3(-.5,.75,.9));",
        " float diff=max(0.,dot(normal,key));",
        " float spec=pow(max(0.,dot(normal,normalize(key+vec3(0,0,1)))),32.);",
        " float rim=pow(1.-max(0.,normal.z),3.);",
        " return base*(.56+.54*diff)+vec3(.30*spec+.085*rim);",
        "}"
    ].join("\n");
    const global="uniform mat3 rot;uniform vec3 shift;uniform vec3 scale;";
    const shapes=program(global+[
        "layout(location=0)in vec3 center;",
        "layout(location=1)in mat3 axes;",
        "layout(location=4)in vec3 color;",
        "layout(location=5)in float bands;",
        "flat out mat3 inv;",
        "flat out vec3 base;flat out float origin_z;flat out float grid;",
        "out vec2 xy;",
        "void main(){",
        " vec3 p=rot*center+shift;",
        " mat3 e=rot*axes;",
        " mat3 t=transpose(e);",
        " vec2 extent=vec2(length(t[0]),length(t[1]));",
        " xy=extent*vec2((gl_VertexID&1)==0?-1.:1.,(gl_VertexID&2)==0?-1.:1.);",
        " inv=inverse(e);origin_z=p.z;grid=bands;base=color;",
        " gl_Position=vec4((p.xy+xy)*scale.xy,p.z*scale.z,1.);",
        "}"
    ].join("\n"),global+lighting+[
        "flat in mat3 inv;flat in vec3 base;flat in float origin_z;flat in float grid;",
        "in vec2 xy;out vec4 outColor;",
        "void main(){",
        " vec3 start=inv*vec3(xy,0.);vec3 dir=inv[2];",
        " float a=dot(dir,dir),b=dot(start,dir);",
        " float delta=b*b-a*(dot(start,start)-1.);",
        " if(delta<0.)discard;",
        " float z=(sqrt(delta)-b)/a;",
        " vec3 pos=start+z*dir;",
        " vec3 n=normalize(transpose(inv)*pos);",
        " vec3 rgb=illuminate(n,base);",
        " if(grid>.5){",
        "  vec3 w=abs(pos)/max(vec3(.00001),fwidth(pos));",
        "  float line=min(w.x,min(w.y,w.z));",
        "  rgb*=.57+.43*smoothstep(.08,1.05,line);",
        " }",
        " gl_FragDepth=.5+.5*(origin_z+z)*scale.z;outColor=vec4(rgb,1);",
        "}"
    ].join("\n"));
    const cylinders=program(global+[
        "layout(location=0)in vec3 start;layout(location=1)in vec3 finish;",
        "layout(location=2)in vec3 color;layout(location=3)in float radius;",
        "out vec3 normal;flat out vec3 base;",
        "void main(){",
        " int i=gl_VertexID/2;float a=float(i)*6.28318530718/16.;",
        " vec3 axis=normalize(finish-start);",
        " vec3 x=normalize(cross(axis,abs(axis.x)>.7?vec3(0,1,0):vec3(1,0,0)));",
        " vec3 y=cross(axis,x);",
        " vec3 v=cos(a)*x+sin(a)*y;",
        " vec3 point=(gl_VertexID&1)==0?start:finish;",
        " vec3 p=rot*(point+radius*v)+shift;",
        " normal=rot*v;base=color;",
        " gl_Position=vec4(p*scale,1);",
        "}"
    ].join("\n"),lighting+[
        "in vec3 normal;flat in vec3 base;out vec4 outColor;",
        "void main(){outColor=vec4(illuminate(normalize(normal),base),1.);}"
    ].join("\n"));
    const faces=program(global+[
        "layout(location=0)in vec3 point;layout(location=1)in vec3 color;",
        "out vec3 base;",
        "void main(){gl_Position=vec4((rot*point+shift)*scale,1);base=color;}"
    ].join("\n"),"in vec3 base;out vec4 outColor;void main(){outColor=vec4(base,.22);}");
    function geometry(info,widths,instance){
        info.vao=gl.createVertexArray();
        info.buffer=gl.createBuffer();
        info.stride=widths.reduce((a,b)=>a+b,0);
        gl.bindVertexArray(info.vao);
        gl.bindBuffer(gl.ARRAY_BUFFER,info.buffer);
        let offset=0;
        widths.forEach((n,i)=>{
            gl.enableVertexAttribArray(i);
            gl.vertexAttribPointer(i,n,gl.FLOAT,false,info.stride*4,offset*4);
            gl.vertexAttribDivisor(i,instance);
            offset+=n;
        });
        gl.bindVertexArray(null);
    }
    geometry(shapes,[3,3,3,3,3,1],1);
    geometry(cylinders,[3,3,3,1],1);
    geometry(faces,[3,3],0);
    function upload(program,data){
        gl.bindBuffer(gl.ARRAY_BUFFER,program.buffer);
        gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(data),gl.DYNAMIC_DRAW);
        program.count=data.length/program.stride;
    }
    gl.enable(gl.DEPTH_TEST);
    gl.depthFunc(gl.LEQUAL);
    gl.clearColor(0,0,0,0);
    return {
        set(data){
            upload(shapes,data.spheres);
            upload(cylinders,data.bonds);
            upload(faces,data.faces);
        },
        render(matrix,scale,shift){
            gl.viewport(0,0,canvas.width,canvas.height);
            gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
            function use(info){
                gl.useProgram(info.p);gl.bindVertexArray(info.vao);
                gl.uniformMatrix3fv(info.rot,false,matrix);
                gl.uniform3fv(info.scale,scale);gl.uniform3fv(info.shift,shift);
            }
            use(cylinders);
            gl.drawArraysInstanced(gl.TRIANGLE_STRIP,0,34,cylinders.count);
            use(shapes);
            gl.drawArraysInstanced(gl.TRIANGLE_STRIP,0,4,shapes.count);
            if(faces.count){
                use(faces);gl.enable(gl.BLEND);
                gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
                gl.depthMask(false);
                gl.drawArrays(gl.TRIANGLES,0,faces.count);
                gl.depthMask(true);gl.disable(gl.BLEND);
            }
            gl.bindVertexArray(null);
        }
    };
}
