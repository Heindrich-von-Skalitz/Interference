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
y = data[:, 1]

plt.figure(figsize=(10, 6))  # 设置画布大小

plt.plot(x, y, linestyle='-')

plt.xlabel('coordinate(mm)')
plt.ylabel('Intension')
plt.title(comment)

plt.grid(True)

# 生成文件名
timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
safe_comment = comment.strip().replace(' ', '_').replace(':', '-')
filename = f"{safe_comment}_{timestamp}.png"
save_path = os.path.join('./Images', filename)
plt.savefig(save_path, dpi=1000, bbox_inches='tight')
plt.show()