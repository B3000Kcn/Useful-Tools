# 利用 Microsoft Graph 为个人 Outlook.com 邮箱配置服务端收件白名单

通过 Microsoft Graph API 创建服务端收件箱规则，实现指定发件人正常收件、其他进入规则处理链的邮件自动永久删除。

适用于希望将个人 Outlook.com 邮箱作为专用通信邮箱、自动化服务邮箱或 AI Agent 专用邮箱的用户。

## 特性

- 支持个人 Outlook.com 邮箱，已经过实际账号验证。
- 无需 Microsoft 365 企业订阅。
- 无需自行注册 Azure / Microsoft Entra 应用。
- 无需编写代码。
- 无需自行部署服务器或定时任务。
- 无需保持 Outlook 客户端在线。
- 仅需一次性配置，由微软服务器自动执行。
- 支持多个完整发件人地址。
- 无需创建邮件类别。
- 被规则永久删除的邮件不进入「已删除邮件」文件夹。

> [!WARNING]
> 本方案使用 `permanentDelete` 永久删除动作，存在不可恢复的数据丢失风险。
>
> 非白名单发件人发送的验证码、账号安全通知、注册邮件、密码重置邮件等，也可能被永久删除。
>
> 强烈建议仅用于用途明确的独立邮箱，不建议直接应用于日常使用的主邮箱。

> [!IMPORTANT]
> 本方案实现的是**收件箱规则层面的白名单**，不是 SMTP 层面的拒收，也不是完整的邮箱访问控制。
>
> 被微软反垃圾邮件系统直接分流至「垃圾邮件」文件夹的邮件，可能绕过本规则。详见[已知限制](#已知限制)。

---

## 目录

- [原理](#原理)
- [配置步骤](#配置步骤)
- [配置结果](#配置结果)
- [修改白名单](#修改白名单)
- [停用与删除规则](#停用与删除规则)
- [已知限制](#已知限制)
- [实验记录](#实验记录)
- [常见问题](#常见问题)
- [参考资料](#参考资料)

---

## 原理

### Outlook.com 原生白名单的局限

个人 Outlook.com 邮箱提供两种垃圾邮件筛选模式：

| 模式 | 行为 |
| --- | --- |
| 标准（Standard） | 自动识别疑似垃圾邮件，并将其分流至垃圾邮件文件夹 |
| 严格（Strict） | 根据安全发件人等列表决定允许进入收件箱的邮件，其他邮件分流至垃圾邮件文件夹 |

严格模式虽然能够限制进入收件箱的邮件，但被排除的邮件仍然保存在邮箱中。

如果第三方应用拥有整个邮箱的读取权限，那么这些邮件仍有可能被读取。

对于专用通信邮箱而言，理想的行为是：

- 白名单内的邮件正常保留。
- 白名单外的邮件尽可能直接删除，而不是转移到其他文件夹。

### Microsoft Graph 收件箱规则

Microsoft Graph 提供了 `messageRule` 资源，可以通过 REST API 管理 Outlook 收件箱规则。

其中三个关键参数使本方案成为可能：

| 参数 | 作用 |
| --- | --- |
| `conditions` | 定义规则匹配条件 |
| `exceptions.fromAddresses` | 定义不执行本规则的发件人地址 |
| `actions.permanentDelete` | 永久删除匹配的邮件，不保存至已删除邮件文件夹 |

将规则的正向匹配条件设置为空对象，将允许收件的地址设置为例外，即可构造白名单逻辑。

```json
{
  "conditions": {},
  "exceptions": {
    "fromAddresses": []
  },
  "actions": {
    "permanentDelete": true,
    "stopProcessingRules": true
  }
}
```

> [!CAUTION]
> 上述 JSON 仅用于展示规则结构，不可直接提交。
>
> 空白名单配合永久删除动作，可能导致所有经过该规则的邮件被删除。

微软对 `permanentDelete` 的官方定义：

> Indicates whether the message should be permanently deleted and not saved to the Deleted Items folder.

即永久删除邮件，而不将其保存在已删除邮件文件夹中。

### 实际处理流程

推荐采用：

**Outlook 标准垃圾邮件筛选模式 + Graph 自定义白名单规则。**

```mermaid
flowchart TD
    A["收到新邮件"] --> B{"微软服务端垃圾邮件筛选"}
    B -->|普通邮件| C{"Graph WhiteList 规则"}
    B -->|判定为垃圾邮件| D["垃圾邮件文件夹"]
    C -->|命中发件人例外| E["跳过本规则"]
    C -->|未命中发件人例外| F["permanentDelete"]
    E --> G["继续正常投递或后续规则处理"]
    F --> H["永久删除"]
    D --> I["仍然可能被邮箱客户端或第三方应用读取"]

    style G fill:#d4edda,stroke:#28a745,color:#155724
    style H fill:#f8d7da,stroke:#dc3545,color:#721c24
    style D fill:#fff3cd,stroke:#d39e00,color:#856404
    style I fill:#fff3cd,stroke:#d39e00,color:#856404
```

以上为根据实际投递结果整理的逻辑示意，不代表微软内部完整的邮件处理架构。

---

## 配置步骤

### 1. 配置 Outlook.com 安全发件人

打开：

[Outlook.com 垃圾邮件设置](https://outlook.live.com/mail/0/options/mail/junkEmail)

或者通过网页版进入：

**设置 → 邮件 → 垃圾邮件**

在「安全发件人和域」中添加需要允许收件的完整邮箱地址。

例如：

```text
owner@example.com
assistant@example.org
service@example.net
```

其他配置建议：

| 配置项 | 建议值 |
| --- | --- |
| 垃圾邮件筛选模式 | 标准（建议在正式规则配置完成后切换） |
| 阻止非安全发件人的附件、图片和链接 | 开启 |
| 同时信任来自我的联系人的邮件 | 关闭 |
| 安全发件人和域 | 仅添加需要放行的完整邮箱地址 |

不建议将 `gmail.com`、`outlook.com` 等公共邮箱域名整体加入安全发件人列表。

> [!NOTE]
> Outlook 的「安全发件人和域」与 Graph 规则中的 `exceptions.fromAddresses` 是两套独立配置，不会自动同步。
>
> 前者主要影响垃圾邮件筛选，后者决定是否执行本方案的永久删除动作。建议两处维护相同的白名单。

### 2. 打开 Microsoft Graph Explorer

访问微软官方在线 API 调试工具：

[Microsoft Graph Explorer](https://developer.microsoft.com/graph/graph-explorer)

使用目标 Outlook.com 邮箱对应的微软账号登录。

建议使用浏览器无痕窗口，避免多个微软账号同时登录导致误操作。

确认当前登录的账号无误后再继续。

### 3. 授予必要权限

本方案使用 Microsoft Graph 委托权限：

```text
MailboxSettings.ReadWrite
```

在 Graph Explorer 的 `Modify permissions` 或 `Consent to permissions` 中找到并授予该权限。

本方案不需要额外申请以下邮件内容读写及发送权限：

```text
Mail.Read
Mail.ReadWrite
Mail.Send
```

`MailboxSettings.ReadWrite` 允许管理邮箱设置和收件箱规则，仍属于具有较大影响范围的权限，请谨慎授权。

不需要自行获取或复制 Access Token，也不需要提供账号密码给任何第三方程序。

### 4. 查询现有收件箱规则

请求方法：

```http
GET
```

请求地址：

```http
https://graph.microsoft.com/v1.0/me/mailFolders/inbox/messageRules
```

点击 `Run query`。

如果是没有创建过规则的新邮箱，通常会返回：

```json
{
  "value": []
}
```

实际响应还可能包含 `@odata.context` 等元数据。

如果已经存在其他规则，请先检查：

- 是否存在同名或功能重复的规则。
- 现有规则的执行顺序。
- 是否存在停止后续规则处理的动作。
- 是否存在可能与白名单冲突的移动、转发或删除规则。

建议保存现有规则配置，便于后续恢复。

### 5. 创建白名单规则

请求方法：

```http
POST
```

请求地址：

```http
https://graph.microsoft.com/v1.0/me/mailFolders/inbox/messageRules
```

请求头：

```http
Content-Type: application/json
```

在 `Request body` 中填写以下 JSON。

**务必将全部示例邮箱替换为自己的真实白名单地址。**

为避免直接复制示例导致误删，以下配置默认以停用状态创建规则。

```json
{
  "displayName": "WhiteList",
  "sequence": 1,
  "isEnabled": false,
  "conditions": {},
  "exceptions": {
    "fromAddresses": [
      {
        "emailAddress": {
          "address": "owner@example.com"
        }
      },
      {
        "emailAddress": {
          "address": "assistant@example.org"
        }
      },
      {
        "emailAddress": {
          "address": "service@example.net"
        }
      }
    ]
  },
  "actions": {
    "permanentDelete": true,
    "stopProcessingRules": true
  }
}
```

点击 `Run query`。

成功创建规则时，预期返回：

```http
201 Created
```

响应示例（省略部分字段）：

```json
{
  "id": "YOUR_RULE_ID",
  "displayName": "WhiteList",
  "sequence": 1,
  "isEnabled": false,
  "hasError": false,
  "isReadOnly": false
}
```

记录响应中的 `id`，后续启用、修改、停用和删除规则均需要使用。

#### 参数说明

| 参数 | 配置值 | 说明 |
| --- | --- | --- |
| `displayName` | `"WhiteList"` | 规则名称，可自行修改 |
| `sequence` | `1` | 收件箱规则执行顺序，数值较小的优先执行 |
| `isEnabled` | `false` | 创建时暂不启用，完成核对后再启用 |
| `conditions` | `{}` | 不设置额外的正向匹配条件 |
| `exceptions.fromAddresses` | 地址数组 | 白名单发件人 |
| `actions.permanentDelete` | `true` | 永久删除，不进入已删除邮件文件夹 |
| `actions.stopProcessingRules` | `true` | 本规则执行动作后停止处理后续规则 |

需要增加白名单成员时，在 `fromAddresses` 数组中继续添加以下结构即可：

```json
{
  "emailAddress": {
    "address": "another@example.com"
  }
}
```

> [!CAUTION]
> 白名单必须配置在 `exceptions.fromAddresses` 中。
>
> 如果误写到 `conditions.fromAddresses`，将导致逻辑反转，指定的白名单发件人反而成为永久删除目标。

本方案中的 `WhiteList` 仅为规则名称，不是 Outlook 邮件类别，无需创建同名类别。

### 6. 启用规则

重新查询规则列表，确认以下内容：

- 规则名称正确。
- 白名单地址完整且无拼写错误。
- 没有多余的示例地址。
- `conditions` 未设置其他限制。
- `permanentDelete` 已配置为 `true`。
- `hasError` 为 `false`。

确认无误后，启用规则。

请求方法：

```http
PATCH
```

请求地址：

```http
https://graph.microsoft.com/v1.0/me/mailFolders/inbox/messageRules/{rule-id}
```

将 `{rule-id}` 替换为上一步返回的实际规则 ID，不保留花括号。

请求正文：

```json
{
  "isEnabled": true
}
```

再次查询规则列表，确认规则已经启用。

如果已充分确认配置内容，也可以在创建规则时直接将 `isEnabled` 设置为 `true`，一次 POST 即可创建并启用正式规则。

### 7. 确认垃圾邮件筛选模式

返回 Outlook.com 网页版：

**设置 → 邮件 → 垃圾邮件**

将筛选模式设为：

```text
标准（Standard）
```

保留之前配置的安全发件人列表。

至此配置完成。

规则由微软服务器执行，不需要保持 Graph Explorer 或 Outlook 客户端在线。

---

## 配置结果

在标准垃圾邮件筛选模式下，预期行为如下：

| 邮件类型 | 处理结果 |
| --- | --- |
| 白名单内的普通邮件 | 正常投递，本规则不修改邮件 |
| 白名单外的普通邮件 | 由规则永久删除 |
| 微软直接判定为垃圾邮件的邮件 | 可能进入垃圾邮件文件夹，不经过本规则 |
| 已经存在于收件箱中的历史邮件 | 不会因为创建规则而自动重新处理 |
| 手动移入收件箱的邮件 | 本次实测未触发自动规则执行 |

建议使用两个由自己控制的邮箱进行验证：

1. 使用白名单内的邮箱发送一封普通测试邮件。
2. 使用不在白名单、也不在阻止列表中的邮箱发送另一封普通测试邮件。
3. 检查收件箱、垃圾邮件及已删除邮件文件夹。

测试邮件应使用无价值的纯文本内容，避免因永久删除造成实际损失。

---

## 修改白名单

首先查询现有规则：

```http
GET https://graph.microsoft.com/v1.0/me/mailFolders/inbox/messageRules
```

找到 `displayName` 为 `WhiteList` 的规则，获取其 `id`。

请求方法：

```http
PATCH
```

请求地址：

```http
https://graph.microsoft.com/v1.0/me/mailFolders/inbox/messageRules/{rule-id}
```

请求正文：

```json
{
  "exceptions": {
    "fromAddresses": [
      {
        "emailAddress": {
          "address": "owner@example.com"
        }
      },
      {
        "emailAddress": {
          "address": "assistant@example.org"
        }
      },
      {
        "emailAddress": {
          "address": "service@example.net"
        }
      },
      {
        "emailAddress": {
          "address": "new-member@example.com"
        }
      }
    ]
  }
}
```

修改时应提交希望保留的完整地址列表，不要假定服务器会自动追加数组成员。

建议在修改期间暂时停用规则，修改完成后重新查询并核对实际保存的地址，再重新启用。

同时记得维护 Outlook 网页版中的安全发件人列表。

---

## 停用与删除规则

### 临时停用

请求方法：

```http
PATCH
```

请求地址：

```http
https://graph.microsoft.com/v1.0/me/mailFolders/inbox/messageRules/{rule-id}
```

请求正文：

```json
{
  "isEnabled": false
}
```

### 重新启用

对同一个地址发送 PATCH 请求：

```json
{
  "isEnabled": true
}
```

### 彻底删除规则

请求方法：

```http
DELETE
```

请求地址：

```http
https://graph.microsoft.com/v1.0/me/mailFolders/inbox/messageRules/{rule-id}
```

请求正文留空。

成功时预期返回：

```http
204 No Content
```

删除规则不会删除现有邮件，也不会修改 Outlook 的垃圾邮件筛选设置。

> [!WARNING]
> 停用或删除规则只能阻止规则继续执行，不能撤销此前已经发生的永久删除操作。

---

## 已知限制

### 1. 无法直接为垃圾邮件文件夹创建规则

Microsoft Graph 的 `messageRules` 仅支持 Inbox 文件夹。

以下请求已经过个人 Outlook.com 账号实际验证：

```http
GET https://graph.microsoft.com/v1.0/me/mailFolders/junkemail/messageRules
```

```http
GET https://graph.microsoft.com/v1.0/me/mailFolders/deleteditems/messageRules
```

两者均返回：

```json
{
  "error": {
    "code": "MailFolderNotSupportedError",
    "message": "MessageRules are supported only for 'Inbox' mail folder."
  }
}
```

因此不能通过简单替换 REST API 路径中的文件夹名称，为垃圾邮件或已删除邮件文件夹创建独立的自动删除规则。

### 2. 微软反垃圾邮件筛选可能先于收件箱规则执行

即使将 `sequence` 设置为 `1`，也不能保证收件箱规则在微软反垃圾邮件系统之前执行。

`sequence` 控制的是收件箱规则之间的执行顺序，而不是整个邮件投递系统的处理顺序。

实际测试中，被微软直接判定为垃圾邮件的邮件仍然进入了垃圾邮件文件夹。

### 3. 为什么不使用严格模式？

严格模式会主动将大量白名单以外的邮件分流至垃圾邮件文件夹。

这意味着本可以被 Graph 白名单规则永久删除的普通邮件，反而可能因提前分流而绕过规则。

| 邮件类型 | 严格模式 | 标准模式 + WhiteList |
| --- | --- | --- |
| 白名单内普通邮件 | 正常收件 | 正常收件 |
| 白名单外普通邮件 | 通常进入垃圾邮件 | 进入规则处理链后永久删除 |
| 微软判定的垃圾邮件 | 进入垃圾邮件 | 仍可能进入垃圾邮件 |

因此，如果目标是尽可能减少非白名单邮件的留存，推荐使用标准模式配合 Graph 白名单规则。

### 4. 无法彻底关闭个人 Outlook.com 的服务端垃圾邮件分流

截至本文实测及资料核查时，未发现个人 Outlook.com 账号具有官方支持的以下配置：

- 完全关闭服务端垃圾邮件自动分流。
- 强制所有已接收邮件统一经过收件箱规则。
- 将所有垃圾邮件的处理动作改为直接永久删除。
- 自定义垃圾邮件文件夹的自动清理周期。
- 针对任意发件人配置 SMTP 层面的直接拒收。

以下容易混淆的选项也不能直接作为替代方案：

| 功能 | 实际适用范围 |
| --- | --- |
| `No Automatic Filtering` | 经典 Outlook 客户端自身的垃圾邮件筛选 |
| `Don't move email to my Junk Email folder` | 旧版组织 Exchange Server Outlook Web App |
| `Set-MailboxJunkEmailConfiguration` | Exchange 管理功能，不是个人 Outlook.com 的公开管理入口 |
| Exchange Online Mail Flow Rules | 组织邮箱管理员策略 |

此外，Microsoft Graph beta 文档中出现的以下两个名称：

```text
junkMailDeletion
isJunkMailRuleEnabled
```

属于 `security.submissionResult` 资源中描述邮件处理状态的枚举值，并非已经确认可以通过 `mailboxSettings` 修改的个人邮箱设置属性。

### 5. 阻止发件人不等于永久删除

Outlook 的「阻止发件人」功能通常会将对应邮件移动至垃圾邮件文件夹，而不是直接拒绝投递。

因此，如果目的是让非白名单普通邮件由 Graph 规则永久删除，额外将发件人加入阻止列表并不一定有帮助，反而可能使其绕过收件箱规则。

### 6. 永久删除不等于底层物理数据即时销毁

`permanentDelete` 的官方定义明确表示邮件不会保存至已删除邮件文件夹。

但这并不等价于微软服务器上的所有副本、底层恢复区域或备份数据均已立即物理销毁。

本方案不提供数据合规销毁方面的保证。

### 7. 不适合作为 AI Agent 的独立安全边界

本方案可以减少非白名单邮件的留存，但不能保证第三方应用或 AI Agent 永远无法接触陌生邮件。

原因包括：

- 垃圾邮件文件夹仍可能存在未经过规则处理的邮件。
- 拥有全邮箱读取权限的应用可能访问其他文件夹。
- 无法根据本方案保证邮件在被删除前从未被其他服务读取或索引。
- 发件人地址匹配本身不等于发件人身份认证。
- 即使来自可信发件人的邮件，也可能包含不可信的转发内容或附件。
- 收件箱规则不限制邮件的出站收件人。

如果需要为 AI Agent 建立强制性的邮件访问边界，应考虑独立的邮件网关，在邮件内容进入 Agent 上下文之前执行身份验证、白名单检查和权限控制，并限制 Agent 绕过网关直接访问邮箱的能力。

---

## 实验记录

### 实验环境

| 项目 | 内容 |
| --- | --- |
| 实验日期 | 2026-12-19 |
| 邮箱类型 | 个人 Outlook.com 邮箱 |
| API | Microsoft Graph v1.0 |
| 调试工具 | Microsoft Graph Explorer |
| 规则管理权限 | `MailboxSettings.ReadWrite` |
| 白名单数量 | 7 个完整邮箱地址 |

### 实验一：文件夹支持范围

分别查询三个文件夹的规则列表。

| 文件夹 | 结果 |
| --- | --- |
| `inbox` | 正常返回规则列表 |
| `junkemail` | `MailFolderNotSupportedError` |
| `deleteditems` | `MailFolderNotSupportedError` |

结论：Microsoft Graph 收件箱规则接口不能直接用于其他两个文件夹。

### 实验二：无损规则触发测试

在严格模式下创建一条仅针对指定邮件主题添加分类的规则。

规则结构如下：

```json
{
  "displayName": "Inbox Rule Probe",
  "sequence": 1,
  "isEnabled": true,
  "conditions": {
    "subjectContains": [
      "InboxRuleProbe123"
    ]
  },
  "actions": {
    "assignCategories": [
      "Probe-Hit"
    ],
    "stopProcessingRules": false
  }
}
```

上述测试主题及类别名称已经替换为通用示例。复现实验时可预先创建对应的测试类别。

实际观察结果：

| 操作 | 结果 |
| --- | --- |
| 白名单内邮箱发送匹配主题的邮件 | 进入收件箱，成功添加分类 |
| 白名单外测试邮箱发送匹配主题的邮件 | 进入垃圾邮件，未添加分类 |
| 将上述垃圾邮件手动移回收件箱 | 未自动添加分类 |

实验结果支持以下判断：

收件箱规则更接近新邮件投递阶段的处理机制，而不是对收件箱文件夹内容变化的持续监听机制。

本次实验没有进一步区分明确阻止的发件人与普通陌生发件人的全部内部投递路径。

### 实验三：正式永久删除规则

将垃圾邮件筛选切换为标准模式，使用七个完整发件人地址作为例外，创建正式的 `WhiteList` 规则。

实际观察结果：

- 非白名单普通邮件直接消失。
- 被微软判定为垃圾邮件的邮件仍进入垃圾邮件文件夹。

该实验验证了个人 Outlook.com 账号能够接受并实际应用以下规则组合：

```text
conditions = {}
exceptions.fromAddresses = 指定邮箱地址列表
actions.permanentDelete = true
actions.stopProcessingRules = true
```

本次实验未独立验证微软底层邮件恢复区域及最终物理清除状态。

---

## 常见问题

### 是否需要 Microsoft 365 企业邮箱？

不需要。

本方案已经在个人 Outlook.com 邮箱中实际配置并验证。

### 是否需要自己注册 Azure 应用？

不需要。

可以直接使用微软官方提供的 Microsoft Graph Explorer 完成一次性配置。

如果需要开发独立的自动化管理程序，则需要另行处理应用注册和授权等问题。

### 配置完成后是否需要保持 Graph Explorer 登录？

不需要。

Graph Explorer 用于创建和管理规则，正式规则由微软服务器执行。

### 是否需要保持电脑或服务器开机？

不需要。

本方案不依赖本地客户端规则、定时任务或者常驻脚本。

### 是否必须创建 Outlook 邮件类别？

不需要。

`WhiteList` 只是规则名称，白名单逻辑由 `exceptions.fromAddresses` 实现，与邮件类别无关。

### 是否可以直接根据通讯录联系人自动放行？

本文方案不具备该功能。

白名单由 Graph 规则中的地址数组显式维护，不会随着通讯录内容或联系人类别的变化而自动更新。

### 为什么不直接使用 `delete`？

Microsoft Graph 提供了不同的规则动作：

| 动作 | 含义 |
| --- | --- |
| `delete` | 删除邮件 |
| `permanentDelete` | 永久删除邮件，不保存至已删除邮件文件夹 |

本方案使用后者，以减少非白名单邮件在普通邮箱文件夹中的留存。

### 为什么白名单邮件不会执行 `stopProcessingRules`？

因为白名单地址配置在 `exceptions` 中。

命中例外时，整条规则会被跳过，包括其中的 `permanentDelete` 和 `stopProcessingRules` 动作。

因此，白名单邮件仍可能继续匹配其他收件箱规则。

### 为什么规则创建成功后仍能看到垃圾邮件？

因为垃圾邮件文件夹不属于该规则能够保证覆盖的处理范围。

这是本方案的主要限制，不一定代表规则配置错误。

### 如何进一步自动清理垃圾邮件？

可以考虑开发独立的 Microsoft Graph 自动清理程序，定期处理以下两个文件夹：

```text
junkemail
deleteditems
```

该方案与本文介绍的收件箱规则属于不同的自动化机制，通常需要额外的 `Mail.ReadWrite` 委托权限以及独立的程序运行环境。

定期清理只能缩短邮件留存时间，不能消除邮件到达与删除之间的访问窗口。

### 常见 API 报错

| 错误代码 | 可能原因 | 处理方法 |
| --- | --- | --- |
| `401 Unauthorized` | 登录状态失效 | 重新登录 Graph Explorer |
| `403 Forbidden` | 权限不足 | 检查并授予 `MailboxSettings.ReadWrite` |
| `MailFolderNotSupportedError` | 尝试为非 Inbox 文件夹管理规则 | 使用 Inbox 规则接口 |
| `ErrorMessageRuleNotFound` | 规则不存在或 ID 已失效 | 重新查询规则列表 |
| `FailedDependency` | Graph 批处理中的前置请求失败 | 检查失败的前置请求 |

---

## 参考资料

### Microsoft Graph

- [Microsoft Graph Explorer](https://developer.microsoft.com/graph/graph-explorer)
- [messageRule 资源类型](https://learn.microsoft.com/en-us/graph/api/resources/messagerule?view=graph-rest-1.0)
- [messageRulePredicates 规则条件与例外](https://learn.microsoft.com/en-us/graph/api/resources/messagerulepredicates?view=graph-rest-1.0)
- [messageRuleActions 规则动作](https://learn.microsoft.com/en-us/graph/api/resources/messageruleactions?view=graph-rest-1.0)
- [List messageRules](https://learn.microsoft.com/en-us/graph/api/mailfolder-list-messagerules?view=graph-rest-1.0)
- [Create messageRule](https://learn.microsoft.com/en-us/graph/api/mailfolder-post-messagerules?view=graph-rest-1.0)
- [Update messageRule](https://learn.microsoft.com/en-us/graph/api/messagerule-update?view=graph-rest-1.0)
- [Delete messageRule](https://learn.microsoft.com/en-us/graph/api/messagerule-delete?view=graph-rest-1.0)
- [Update user mailbox settings](https://learn.microsoft.com/en-us/graph/api/user-update-mailboxsettings?view=graph-rest-1.0)
- [Microsoft Graph permissions reference](https://learn.microsoft.com/en-us/graph/permissions-reference)
- [security.submissionResult（beta）](https://learn.microsoft.com/en-us/graph/api/resources/security-submissionresult?view=graph-rest-beta)

### Outlook 与 Exchange

- [Filter junk email and spam in Outlook](https://support.microsoft.com/en-us/outlook/filter-junk-email-and-spam-in-outlook)
- [Change the level of protection in the Junk Email Filter](https://support.microsoft.com/en-us/outlook/change-the-level-of-protection-in-the-junk-email-filter-in-outlook)
- [Block or allow (junk email settings)](https://support.microsoft.com/en-au/outlook/block-or-allow-junk-email-settings)
- [Configure junk email settings on Exchange Online mailboxes](https://learn.microsoft.com/en-us/defender-office-365/configure-junk-email-settings-on-exo-mailboxes)

---

## 总结

通过 Microsoft Graph Explorer 创建包含发件人例外和永久删除动作的收件箱规则，可以在个人 Outlook.com 邮箱中实现一种无需自行部署、由微软服务器自动执行的收件白名单方案。

核心配置仅包含：

- 一条收件箱规则。
- 一份发件人例外列表。
- 一个永久删除动作。

配合 Outlook 标准垃圾邮件筛选模式，可以自动删除进入收件箱规则处理链的非白名单邮件。

但由于微软服务端垃圾邮件分流机制的存在，本方案并不能实现整个邮箱层面的绝对白名单，也不能替代独立的身份认证和访问控制机制。
