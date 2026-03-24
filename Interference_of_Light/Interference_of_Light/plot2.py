import numpy as np
import matplotlib.pyplot as plt
import os
from datetime import datetime

comment = ""
with open('./Data/latest.txt', 'r') as f:
    for line in f:
        if line.startswith('#'):
            # 去除开头的 # 和空白符，并合并为字符串
            comment += line.lstrip('#').strip() + '\n'
            break
    comment = comment.strip()  # 去除末尾多余的空行

data = np.loadtxt('./Data/latest.txt', comments='#')
x = data[:, 0]
y1 = data[:, 1]
y2 = data[:, 2]
y3 = data[:, 3]

# 创建画布和左侧Y轴
plt.figure(figsize=(10, 6))  # 设置画布大小

# 绘制三条曲线并指定颜色
plt.plot(x, y1, linestyle='-', color='yellow', label='Жёлтый')
plt.plot(x, y2, linestyle='-', color='green',  label='Зелёный')
plt.plot(x, y3, linestyle='-', color='blue',   label='Синий')

# 统一Y轴范围
y_min = min(np.min(y1), np.min(y2), np.min(y3))
y_max = max(np.max(y1), np.max(y2), np.max(y3))
plt.ylim(y_min, y_max)

plt.xlabel('Radius(mm)')
plt.ylabel('Intensity')
plt.title(comment)
plt.grid(True)
plt.legend()  # 图例会自动匹配颜色

timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
safe_comment = comment.strip().replace(' ', '_').replace(':', '-')
filename = f"{safe_comment}_{timestamp}.png"
save_path = os.path.join('./Images', filename)
plt.savefig(save_path, dpi=1000, bbox_inches='tight')
plt.show()