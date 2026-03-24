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

# 创建画布和左侧Y轴
fig, ax1 = plt.subplots(figsize=(10, 6))

# 绘制右侧Y轴数据
ax1.plot(x, y2, color='red', label='Видимость')
ax1.set_xlabel('coordinate(mm)')
ax1.set_ylabel('Видимость', color='red')
ax1.tick_params(axis='y', labelcolor='red')

# 创建右侧Y轴（共享同一X轴）
ax2 = ax1.twinx()

# 绘制左侧Y轴数据
ax2.plot(x, y1, color='blue', label='Интенсивность')
ax2.set_xlabel('coordinate(mm)')
ax2.set_ylabel('Интенсивность', color='blue')
ax2.tick_params(axis='y', labelcolor='blue')

# 自动调整坐标轴范围（默认已启用，也可手动设置）
ax1.set_ylim(auto=True)  # 自动调整左侧Y轴
ax2.set_ylim(auto=True)  # 自动调整右侧Y轴

# 合并图例（可选）
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2, loc='upper left')

# 生成文件名
timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
safe_comment = comment.strip().replace(' ', '_').replace(':', '-')
filename = f"{safe_comment}_{timestamp}.png"
save_path = os.path.join('./Images', filename)
plt.savefig(save_path, dpi=1000, bbox_inches='tight')
plt.show()