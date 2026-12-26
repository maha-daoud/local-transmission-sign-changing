import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
from scipy.sparse import coo_matrix, kron
from scipy.sparse.linalg import spsolve
from PIL import Image
from pathlib import Path

out = Path(__file__).resolve().parent / 'Results'
out.mkdir(parents=True, exist_ok=True)
N = 40
x = np.linspace(-1, 1, 2 * N + 1)
y = np.linspace(0, 1, N + 1)
X, Y = np.meshgrid(x, y)


def matrices(z, w):
    n = len(z)
    i, j, k, m = ([], [], [], [])
    for e, h in enumerate(np.diff(z)):
        ke = w[e] / h * np.array([[1.0, -1.0], [-1.0, 1.0]])
        me = w[e] * h / 6 * np.array([[2.0, 1.0], [1.0, 2.0]])
        for a in range(2):
            for b in range(2):
                i.append(e + a)
                j.append(e + b)
                k.append(ke[a, b])
                m.append(me[a, b])
    return tuple((coo_matrix((v, (i, j)), shape=(n, n)).tocsr()[1:-1, 1:-1] for v in (k, m)))


kl, ml = matrices(x, np.r_[np.ones(N), np.zeros(N)])
kr, mr = matrices(x, np.r_[np.zeros(N), np.ones(N)])
ky, my = matrices(y, np.ones(N))
AL = kron(my, kl) + kron(ky, ml)
AR = kron(my, kr) + kron(ky, mr)
fx = np.zeros(len(x))
fx[:N] = x[1] - x[0]
fx[0] /= 2
fx[N] = (x[1] - x[0]) / 2
hy = y[1] - y[0]
fy = 2 * (1 - np.cos(np.pi * hy)) / (hy * np.pi ** 2) * np.sin(np.pi * y[1:-1])
b = np.kron(fy, fx[1:-1])


def exact(c):
    p = np.pi
    a = np.tanh(p / 2) * np.tanh(p) / (p * p * (1 + c))
    w = (1 - np.cosh(p * (x + 0.5)) / np.cosh(p / 2)) / p ** 2
    q = np.where(x <= 0, w + a * np.sinh(p * (x + 1)) / np.sinh(p), a * np.sinh(p * (1 - x)) / np.sinh(p))
    return np.sin(p * y[:, None]) * q[None, :]


def solve(c):
    z = np.zeros_like(X)
    z[1:-1, 1:-1] = spsolve((AL + c * AR).tocsc(), b).reshape(len(y) - 2, len(x) - 2)
    return z


d = np.geomspace(0.9, 0.005, 21)
cs = np.r_[-1 + d, -1.0, -1 - d[::-1]]
sol = [None if c == -1 else solve(c) for c in cs]
peaks = np.array([np.nan if z is None else np.max(abs(z)) for z in sol])
errs = [np.linalg.norm(z - exact(c)) / np.linalg.norm(exact(c)) for c, z in zip(cs, sol) if z is not None]
print('Maximum relative nodal error:', max(errs), flush=True)
print('Amplitude range:', np.nanmin(peaks), np.nanmax(peaks), flush=True)
np.savetxt(out / 'contrast_amplitudes.csv', np.c_[cs, peaks], delimiter=',', header='contrast,max_abs_u', comments='')

fig = plt.figure(figsize=(10, 4.8), dpi=100, facecolor='white')
ax = fig.add_axes([0.065, 0.31, 0.5, 0.48])
bx = fig.add_axes([0.66, 0.22, 0.3, 0.56])
cx = fig.add_axes([0.09, 0.16, 0.45, 0.035])
lim = float(np.nanmax(peaks)) * 1.015
norm = SymLogNorm(linthresh=0.08, vmin=-lim, vmax=lim, base=10)
img = ax.pcolormesh(X, Y, sol[0], cmap='RdBu_r', norm=norm, shading='gouraud')
ax.set_aspect('equal')
ax.set_xlabel('$x$')
ax.set_ylabel('$y$')
ax.set_xticks([-1, -0.5, 0, 0.5, 1])
ax.set_yticks([0, 0.5, 1])
ax.axvline(0, color='#20242c', ls='--', lw=1)
ax.text(-0.5, 1.05, '$\\sigma_1=1$', ha='center', fontsize=12)
rl = ax.text(0.5, 1.05, '', ha='center', fontsize=12)
cb = fig.colorbar(img, cax=cx, orientation='horizontal', ticks=[-10, -1, -0.1, 0, 0.1, 1, 10])
cb.set_label('$u_h$ (symmetric log scale)', fontsize=9)
cb.ax.tick_params(labelsize=8)
bx.set_title('Cross-section at $y=0.5$', fontsize=12, pad=10)
bx.set_xlim(-1, 1)
bx.set_ylim(-lim, lim)
bx.set_yscale('symlog', linthresh=0.08)
bx.set_yticks([-10, -1, -0.1, 0, 0.1, 1, 10])
bx.set_yticklabels(['−10', '−1', '−0.1', '0', '0.1', '1', '10'])
bx.set_xlabel('$x$')
bx.set_ylabel('$u_h(x,0.5)$')
bx.grid(alpha=0.18)
bx.axvline(0, ls='--', color='0.5', lw=1)
bx.axhline(0, color='0.5', lw=0.7)
line, = bx.plot(x, sol[0][N // 2], color='#685098', lw=2.8)
subtitle = fig.text(0.5, 0.865, '', ha='center', fontsize=13)
peaklabel = fig.text(0.81, 0.08, '', ha='center', fontsize=11, color='#43326c')
frames = []
dur = []
for j, (c, z) in enumerate(zip(cs, sol)):
    rl.set_text('$\\sigma_2=' + f'{c:.3f}' + '$')
    img.set_visible(z is not None)
    if z is None:
        line.set_data([], [])
        subtitle.set_text('$\\kappa=-1$  |  critical contrast')
        peaklabel.set_text('No finite solution')
    else:
        img.set_array(z.ravel())
        line.set_data(x, z[N // 2])
        subtitle.set_text('$\\kappa=\\sigma_2/\\sigma_1=' + f'{c:.3f}' + '$')
        peaklabel.set_text('$\\Vert u_h\\Vert_\\infty=' + f'{peaks[j]:.3f}' + '$')
    fig.canvas.draw()
    im = Image.fromarray(np.asarray(fig.canvas.buffer_rgba()).copy()).convert('RGB')
    frames.append(im)
    dur.append(1900 if z is None else 850 if j in [0, len(cs) - 1] else 170)
    if j in [0, 20, 21, 22, len(cs) - 1]:
        im.save(out / f'contrast_{c:.3f}.png')
frames[0].save(out / 'critical_contrast.gif', save_all=True, append_images=frames[1:], duration=dur, loop=0, disposal=2, optimize=False)
plt.close(fig)

fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=150)
for mask, label, col, m in [(cs > -1, '$\\kappa>-1$', '#685098', 'o'), (cs < -1, '$\\kappa<-1$', '#217c91', 's')]:
    ax.loglog(abs(1 + cs[mask]), peaks[mask], marker=m, ms=4, lw=1.6, label=label, color=col)
q = np.geomspace(0.005, 0.9, 100)
ax.loglog(q, np.tanh(np.pi / 2) * np.tanh(np.pi) / (np.pi ** 2 * q), '--', color='0.35', lw=1.2, label='$C/|1+\\kappa|$')
ax.set_xlabel('$|1+\\kappa|$')
ax.set_ylabel('$\\Vert u_h\\Vert_\\infty$')
ax.set_title('Amplification near the critical contrast', color='#43326c')
ax.grid(True, which='both', alpha=0.18)
ax.legend()
fig.tight_layout()
fig.savefig(out / 'contrast_amplification.png', bbox_inches='tight')
plt.close(fig)
